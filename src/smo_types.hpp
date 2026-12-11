#ifndef NCS_EXT_SMO_TYPES_HPP
#define NCS_EXT_SMO_TYPES_HPP

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <queue>
#include <thread>
#include <vector>

#ifdef __linux__
#include <sched.h>
#endif

namespace ncs_ext_smo {

struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t seed = 0x9e3779b97f4a7c15ULL) : state(seed) {}

    inline uint64_t NextU64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    inline uint32_t NextU32() { return static_cast<uint32_t>(NextU64()); }

    inline uint32_t Bounded(uint32_t bound) {
        return (bound <= 1u) ? 0u : static_cast<uint32_t>(NextU64() % bound);
    }
};

inline uint64_t HashU64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Scoped lightweight C++17 thread pool:
// - Zero static globals (dlclose-safe, concurrent-call safe, zero OpenMP conflict)
// - Safe nested ParallelIndex via shared BatchState + work-stealing drain (zero dangling stack refs)
// - Avoids 1-core affinity starvation when host sets OMP_PROC_BIND=close
class ScopedThreadPool {
public:
    explicit ScopedThreadPool(int32_t numThreads)
        : numWorkers_(std::max<int32_t>(1, numThreads)), stop_(false) {
        if (numWorkers_ > 1) {
#ifdef __linux__
            // If host OpenMP pinned the main thread to a narrow cpuset (e.g. OMP_PROC_BIND=close
            // with OMP_PLACES=cores pins to 1 core = 2 SMT threads, so CPU_COUNT == 2 < numWorkers_),
            // widen worker threads to a NUMA-local core window covering numWorkers_ CPUs!
            cpu_set_t curSet;
            CPU_ZERO(&curSet);
            bool needWiden = false;
            int32_t anchorCpu = 0;
            if (sched_getaffinity(0, sizeof(curSet), &curSet) == 0 && CPU_COUNT(&curSet) < numWorkers_) {
                needWiden = true;
                int curCpu = sched_getcpu();
                if (curCpu >= 0) anchorCpu = curCpu;
            }
            int32_t hwCpus = static_cast<int32_t>(std::thread::hardware_concurrency());
            if (hwCpus <= 0) hwCpus = numWorkers_;
            int32_t winSize = std::min<int32_t>(hwCpus, std::max<int32_t>(numWorkers_ * 2, 32));
            int32_t winStart = (anchorCpu / std::max<int32_t>(1, winSize)) * winSize;
            int32_t winEnd = std::min<int32_t>(hwCpus, winStart + winSize);
            if (needWiden) {
                origMainSet_ = curSet;
                restoreMainAffinity_ = true;
                cpu_set_t wideSet;
                CPU_ZERO(&wideSet);
                int32_t hi = std::min<int32_t>(winEnd, CPU_SETSIZE);
                for (int32_t c = winStart; c < hi; ++c) CPU_SET(c, &wideSet);
                (void)sched_setaffinity(0, sizeof(wideSet), &wideSet);
            }
#endif
            workers_.reserve(static_cast<size_t>(numWorkers_ - 1));
            for (int32_t t = 1; t < numWorkers_; ++t) {
                workers_.emplace_back([this
#ifdef __linux__
                                       , needWiden, winStart, winEnd
#endif
                                       ]() {
#ifdef __linux__
                    if (needWiden) {
                        cpu_set_t wideSet;
                        CPU_ZERO(&wideSet);
                        int32_t hi = std::min<int32_t>(winEnd, CPU_SETSIZE);
                        for (int32_t c = winStart; c < hi; ++c) CPU_SET(c, &wideSet);
                        (void)sched_setaffinity(0, sizeof(wideSet), &wideSet);
                    }
#endif
                    WorkerLoop();
                });
            }
        }
    }

    ~ScopedThreadPool() {
        if (!workers_.empty()) {
            {
                std::lock_guard<std::mutex> lk(mtx_);
                stop_ = true;
            }
            cv_.notify_all();
            for (auto& th : workers_) {
                if (th.joinable()) th.join();
            }
        }
#ifdef __linux__
        if (restoreMainAffinity_) {
            (void)sched_setaffinity(0, sizeof(origMainSet_), &origMainSet_);
        }
#endif
    }

    ScopedThreadPool(const ScopedThreadPool&) = delete;
    ScopedThreadPool& operator=(const ScopedThreadPool&) = delete;

    int32_t NumThreads() const { return numWorkers_; }

    // Execute N independent tasks in parallel (calling thread participates; safe for nested calls).
    // Uses heap-allocated BatchState + helper completion barrier so NO stack variable is ever accessed
    // after ParallelIndex returns.
    template <typename Fn>
    void ParallelIndex(int32_t count, Fn&& fn) {
        if (count <= 0) return;
        if (count == 1 || numWorkers_ <= 1) {
            for (int32_t i = 0; i < count; ++i) fn(i);
            return;
        }
        struct BatchState {
            std::atomic<int32_t> nextIdx{0};
            std::atomic<int32_t> doneCount{0};
            std::atomic<int32_t> pendingHelpers{0};
            int32_t count = 0;
            Fn* fnPtr = nullptr;
        };
        auto st = std::make_shared<BatchState>();
        st->count = count;
        st->fnPtr = &fn;
        const int32_t helpers = std::min<int32_t>(numWorkers_ - 1, count - 1);
        st->pendingHelpers.store(helpers, std::memory_order_relaxed);

        {
            std::lock_guard<std::mutex> lk(mtx_);
            for (int32_t h = 0; h < helpers; ++h) {
                tasks_.push([st]() {
                    for (;;) {
                        int32_t idx = st->nextIdx.fetch_add(1, std::memory_order_relaxed);
                        if (idx >= st->count) break;
                        (*st->fnPtr)(idx);
                        st->doneCount.fetch_add(1, std::memory_order_release);
                    }
                    st->pendingHelpers.fetch_sub(1, std::memory_order_release);
                });
            }
        }
        cv_.notify_all();

        for (;;) {
            int32_t idx = st->nextIdx.fetch_add(1, std::memory_order_relaxed);
            if (idx >= count) break;
            fn(idx);
            st->doneCount.fetch_add(1, std::memory_order_release);
        }

        // Wait until BOTH all work items finished AND every queued helper lambda has exited!
        // Actively drain queued tasks while waiting so nested calls can never deadlock.
        while (st->doneCount.load(std::memory_order_acquire) < count ||
               st->pendingHelpers.load(std::memory_order_acquire) > 0) {
            std::function<void()> task;
            {
                std::lock_guard<std::mutex> lk(mtx_);
                if (!tasks_.empty()) {
                    task = std::move(tasks_.front());
                    tasks_.pop();
                }
            }
            if (task) {
                task();
            } else {
                std::this_thread::yield();
            }
        }
    }

    template <typename Fn>
    void ParallelFor(int32_t begin, int32_t end, int32_t grain, Fn&& fn) {
        int32_t total = end - begin;
        if (total <= 0) return;
        if (numWorkers_ <= 1 || total <= grain) {
            fn(begin, end);
            return;
        }
        int32_t maxChunks = std::min<int32_t>(numWorkers_ * 4, (total + grain - 1) / grain);
        int32_t chunk = (total + maxChunks - 1) / maxChunks;
        int32_t nChunks = (total + chunk - 1) / chunk;
        ParallelIndex(nChunks, [&](int32_t c) {
            int32_t lo = begin + c * chunk;
            int32_t hi = std::min<int32_t>(end, lo + chunk);
            if (lo < hi) fn(lo, hi);
        });
    }

private:
    void WorkerLoop() {
        for (;;) {
            std::function<void()> task;
            {
                std::unique_lock<std::mutex> lk(mtx_);
                cv_.wait(lk, [this]() { return stop_ || !tasks_.empty(); });
                if (stop_ && tasks_.empty()) return;
                task = std::move(tasks_.front());
                tasks_.pop();
            }
            task();
        }
    }

    int32_t numWorkers_;
    bool stop_;
#ifdef __linux__
    bool restoreMainAffinity_ = false;
    cpu_set_t origMainSet_{};
#endif
    std::mutex mtx_;
    std::condition_variable cv_;
    std::queue<std::function<void()>> tasks_;
    std::vector<std::thread> workers_;
};

// Undirected weighted graph in CSR format (no self-loops, unique neighbors per row).
struct WeightedGraph {
    int32_t n = 0;
    std::vector<int64_t> ptr;   // n + 1
    std::vector<int32_t> adj;   // 2 * m
    std::vector<int32_t> vwgt;  // n (positive vertex weights)
    std::vector<int32_t> ewgt;  // 2 * m (positive edge weights)
    int64_t totalWeight = 0;

    int64_t NumDirectedEdges() const { return ptr.empty() ? 0 : ptr.back(); }
};

// Borrowed CSR view of a full symmetric matrix (both upper and lower entries, sorted ascending per row).
struct SmoInputView {
    int32_t n = 0;
    int64_t nnz = 0;
    const int64_t* ptr = nullptr;
    const int32_t* ids = nullptr;
    const double* val = nullptr;
};

// Explicit algorithmic & parallelism configuration (zero process-environment dependency).
struct SmoOptions {
    int32_t numThreads = 1;
    bool deterministic = true;

    // Matching & scaling thresholds
    double mc64WeakDiagRatio = 1e-8;     // Trigger MC64 on z0==0 IPM KKT if |A_ii| < ratio * rowMax[i]
    double mc64MinWeakFrac = 0.015;      // When z0==0 (all nonzero diag), require >=1.5% weak rows to trigger MC64
    double ipmPairSkipDiag = 5e-8;       // On z0==0 IPM KKT, skip 2x2 pairing if both scaled diags >= threshold
    double znHealthyDiagThresh = 0.05;   // Scaled diag threshold separating ZZ (both zero/weak) from ZN pairs
    int32_t znSymLowDegCap = 32;         // Degree cap for symmetric ZZ fusion on pure >70% zero-diag OPF KKT
    double zzSymMinAvgDeg = 80.0;        // Matrix avgDeg threshold for full symmetric ZZ fusion (dense bus KKT)
    int32_t znLiftMaxDeg = 512;          // Max low-side degree for asymmetric ZN supernode fusion (0=off)

    // Structural preprocessing
    int32_t chainLeafChunk = 16;         // Balanced binary-tree leaf chunk for degree-2 chains
    int32_t frontMaxAbsorb = 14;         // Max upper-core degree for post-ND degree-1 slack absorption

    // Nested dissection & leaf ordering
    int32_t leafN = 56;                  // ND stopping vertex count (1x1 graphs; heavy 2x2 KKT widens to >=100)
    int64_t leafW = 72;                  // ND stopping total vertex weight (1x1 graphs; heavy 2x2 widens to >=120)
    int32_t softFrontBonus = 4;          // Soft degree bonus for active-front vertices in Halo-MD (0=pure MMD)
    int32_t maxTrials0 = 8;              // Parallel multi-trial cap at ND depth 0
    int32_t deepTrials = 2;              // Multi-trial count at intermediate depths on sparse planar/network graphs
    bool enableVCycle = true;            // Partition-preserving V-Cycle refinement
    bool wideFlowAllDepths = true;       // Run exact wide-band min-vertex-cut flow on deep levels with small sep
    bool edgeFmBeforeCover = true;       // Run 2-way edge-cut FM before bipartite min-vertex-cover
    double maxImbal = 0.58;              // Max side balance ratio during vertex-separator refinement (1x1 graphs)
};

// Owned zero-copy output of RunSmoCore for direct source-level host integration.
struct SmoCoreResult {
    int32_t n = 0;
    std::vector<int32_t> perm;          // perm[newIdx] = oldIdx
    std::vector<int32_t> invPerm;       // invPerm[oldIdx] = newIdx
    std::vector<int32_t> parent;        // Exact etree in strict DFS post-order: parent[k] in (k, n]
    std::vector<double> scaleFactors;   // Length n, original index space, strictly finite & > 0
    std::vector<int64_t> patternPtr;    // Length n + 1, CSR row pointers of post-ordered symmetric pattern
    std::vector<int32_t> patternIds;    // Length patternPtr[n], sorted ascending per row, symmetric
};

}  // namespace ncs_ext_smo

#endif  // NCS_EXT_SMO_TYPES_HPP
