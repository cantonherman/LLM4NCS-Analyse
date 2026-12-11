#ifndef NCS_EXT_SMO_DRIVER_HPP
#define NCS_EXT_SMO_DRIVER_HPP

#include "NcsLdlSmoExport.h"
#include "smo_matching.hpp"
#include "smo_ordering.hpp"
#include "smo_preprocess.hpp"
#include "smo_types.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>
#include <vector>

namespace ncs_ext_smo {

inline size_t AlignUp8(size_t x) { return (x + 7u) & ~static_cast<size_t>(7u); }

// Core zero-dependency C++17 SMO pipeline (zero-copy output directly into SmoCoreResult):
//   1. Adaptive Pre-Equilibrated MC64 Matching + Dual/Ruiz Scaling + 2x2 Cycle Decomposition
//   2. Structural Reduction (Dense Hub Isolation + Exact Deg-1/Deg-2 Chain Reduction + Twin Compression)
//   3. Parallel Multilevel Nested Dissection (Multi-Trial + Edge-FM + Bipartite Min-Cover + 2S/1S FM + Wide-Flow + Halo-MD)
//   4. Selective Asymmetric Low-to-High 2x2 Supernode Lift + Exact Liu Etree + Size-Sorted DFS Post-Order
inline int RunSmoCore(const SmoInputView& input, const SmoOptions& opts, SmoCoreResult& out) {
    out = SmoCoreResult{};
    const int32_t n = input.n;
    const int64_t nnz = input.nnz;
    if (n < 0 || nnz < 0) return NCS_LDL_RETCODE_INTERNAL_ERROR;
    if (n > 0 && (!input.ptr || (nnz > 0 && (!input.ids || !input.val)))) {
        return NCS_LDL_RETCODE_INTERNAL_ERROR;
    }

    out.n = n;
    if (n <= 1) {
        out.perm.resize(static_cast<size_t>(n));
        out.invPerm.resize(static_cast<size_t>(n));
        out.parent.resize(static_cast<size_t>(n));
        out.scaleFactors.resize(static_cast<size_t>(n));
        if (n == 1) {
            out.perm[0] = 0;
            out.invPerm[0] = 0;
            out.parent[0] = 1;
            out.scaleFactors[0] = 1.0;
        }
        out.patternPtr.assign(input.ptr, input.ptr + static_cast<size_t>(n + 1));
        if (nnz > 0) {
            out.patternIds.assign(input.ids, input.ids + static_cast<size_t>(nnz));
        }
        return NCS_LDL_RETCODE_SUCCESS;
    }

    int32_t reqThreads = (opts.numThreads > 0) ? opts.numThreads : 1;
    int32_t hwThreads = static_cast<int32_t>(std::thread::hardware_concurrency());
    if (hwThreads > 0 && reqThreads > hwThreads) reqThreads = hwThreads;

    // Avoid spawning thread pools on tiny matrices (e.g. 1138_bus, ex9)
    int32_t poolThreads = 1;
    if (n >= 4096 || nnz >= 150000) {
        int32_t scaleCap = std::max<int32_t>(n / 2048, static_cast<int32_t>(nnz / 50000));
        poolThreads = std::min<int32_t>(reqThreads, std::max<int32_t>(1, scaleCap));
    }
    ScopedThreadPool pool(poolThreads);

    // Stage 1: Adaptive Weighted Matching & Scaling
    MatchingResult match = ComputeAdaptiveMatching(input, opts, pool);

    // Stage 2: Structural Preprocessing (2x2 merge, dense hub isolation, deg-1/deg-2 chains, exact twin compression)
    PreprocessedGraph prep = PreprocessGraph(input, match, opts, pool);

    // Stage 3: Parallel Multilevel Nested Dissection + V-Cycle + Boundary-Aware Halo-MD on compressed core graph
    const bool heavy2x2 = (match.num2x2Pairs * 5 >= n);
    std::vector<int32_t> coreOrder = OrderCoreGraph(prep.core, opts, pool, heavy2x2);

    // Stage 4: Unpack mNode ordering -> initial original vertex ordering initPerm[new] = old
    const int32_t frontMaxAbsorb = opts.frontMaxAbsorb;

    // Precompute scaled diagonals for 2x2 orientation & selective Low-to-High supernode lift.
    std::vector<double> scaledDiag(static_cast<size_t>(n), 0.0);
    if (match.num2x2Pairs > 0) {
        pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
            for (int32_t i = lo; i < hi; ++i) {
                const int32_t* beg = input.ids + input.ptr[i];
                const int32_t* end = input.ids + input.ptr[i + 1];
                const int32_t* it = std::lower_bound(beg, end, i);
                if (it != end && *it == i) {
                    int64_t idx = it - input.ids;
                    double si = match.scaleFactors[i];
                    scaledDiag[i] = std::fabs(input.val[idx]) * si * si;
                }
            }
        });
    }

    // Post-ND front-guarded degree-1 slack absorption (ONLY when Ruiz fast-path detected weak slacks).
    std::vector<uint8_t> absorbParent(static_cast<size_t>(prep.nM), 0);
    std::vector<int32_t> extraPreLeaves;
    if (!prep.candLeafIds.empty()) {
        std::vector<int32_t> origToPos(static_cast<size_t>(n), n);
        int32_t curPos = 0;
        for (int32_t cId : coreOrder) {
            for (int32_t p = prep.coreMemberPtr[cId]; p < prep.coreMemberPtr[cId + 1]; ++p) {
                int32_t mId = prep.coreMemberIds[p];
                origToPos[prep.mOrig0[mId]] = curPos++;
            }
        }
        const int32_t coreSpan = std::max<int32_t>(1, curPos);
        for (int32_t mId = 0; mId < prep.nM; ++mId) {
            if (prep.candLeafPtr[mId] == prep.candLeafPtr[mId + 1]) continue;
            int32_t origU = prep.mOrig0[mId];
            int32_t posU = origToPos[origU];
            int32_t upperDeg = 0;
            for (int64_t p = input.ptr[origU]; p < input.ptr[origU + 1]; ++p) {
                int32_t nb = input.ids[p];
                if (nb != origU && origToPos[nb] > posU) ++upperDeg;
            }
            bool inLowFront = (frontMaxAbsorb > 0) && (upperDeg <= frontMaxAbsorb) &&
                              (posU < (coreSpan * 92) / 100);
            if (inLowFront) {
                absorbParent[mId] = 1;
            } else {
                for (int32_t p = prep.candLeafPtr[mId]; p < prep.candLeafPtr[mId + 1]; ++p) {
                    extraPreLeaves.push_back(prep.candLeafIds[p]);
                }
            }
        }
    }

    std::vector<int32_t> initPerm;
    initPerm.reserve(static_cast<size_t>(n));
    std::vector<int32_t> pairPeer(static_cast<size_t>(n), -1);
    // Per-pair completion mode:
    //   pairMode[k] == 0: none
    //   pairMode[k] == 1: asymmetric low-to-high lift (posB -> posA only; isLiftLow[posB] = 1)
    //   pairMode[k] == 2: full symmetric 2x2 union (both posA and posB share N(posA) U N(posB))
    std::vector<uint8_t> pairMode(static_cast<size_t>(n), 0);
    std::vector<uint8_t> isLiftLow(static_cast<size_t>(n), 0);
    int32_t numCompletedPairs = 0;

    const double healthyThresh = opts.znHealthyDiagThresh;
    const int64_t zzOpfSmallCap = static_cast<int64_t>(opts.znSymLowDegCap);
    const int64_t znLiftMaxDeg = static_cast<int64_t>(opts.znLiftMaxDeg);
    const double matAvgDeg = static_cast<double>(nnz) / std::max<int32_t>(1, n);
    // Matrix-level consistent ZZ completion policy (avoids mixed-mode boundary perturbations and mode-2 bloat):
    //   - High-degree dense bus KKT (matAvgDeg >= zzSymMinAvgDeg && heavy 2x2): full symmetric ZZ union (mode 2).
    //   - Pure double-zero OPF KKT (zeroDiagFrac >= 0.70): symmetric ZZ union for hiD <= zzOpfSmallCap, else mode 1.
    //   - All other saddle-point & IPM KKT: pure asymmetric low-to-high lift (mode 1) for both ZZ and ZN pairs!
    const bool useSymZZ = (matAvgDeg >= opts.zzSymMinAvgDeg && match.num2x2Pairs * 4 >= n);
    const bool pureZZOpf = (match.zeroDiagFrac >= 0.70);

    auto emitSingle = [&](int32_t mId) {
        int32_t a = prep.mOrig0[mId];
        int32_t b = prep.mOrig1[mId];
        uint8_t mode = 0;
        if (b >= 0) {
            double da = scaledDiag[a];
            double db = scaledDiag[b];
            int64_t degA = input.ptr[a + 1] - input.ptr[a];
            int64_t degB = input.ptr[b + 1] - input.ptr[b];
            // ALWAYS order the strictly larger scaled diagonal FIRST (never place an exact-zero
            // diagonal ahead of a nonzero diagonal!), breaking near-ties by higher degree first.
            if (db > da * 1.05 || (std::fabs(da - db) <= 0.05 * std::max(da, db) && degB > degA)) {
                std::swap(a, b);
                std::swap(da, db);
                std::swap(degA, degB);
            }
            bool aHealthy = (da >= healthyThresh);
            bool bHealthy = (db >= healthyThresh);
            int64_t hiD = std::max(degA, degB);
            int64_t loD = std::min(degA, degB);
            if (!aHealthy && !bHealthy) {
                if (hiD <= 4096 || loD * 4 >= hiD) {
                    mode = (useSymZZ || (pureZZOpf && hiD <= zzOpfSmallCap)) ? 2 : 1;
                }
            } else if (aHealthy != bHealthy) {
                if (degB <= znLiftMaxDeg) {
                    mode = 1;
                }
            }
        }
        int32_t posA = static_cast<int32_t>(initPerm.size());
        initPerm.push_back(a);
        if (b >= 0) {
            int32_t posB = static_cast<int32_t>(initPerm.size());
            initPerm.push_back(b);
            pairPeer[posA] = posB;
            pairPeer[posB] = posA;
            if (mode > 0) {
                pairMode[posA] = mode;
                pairMode[posB] = mode;
                if (mode == 1) isLiftLow[posB] = 1;
                ++numCompletedPairs;
            }
        }
    };

    for (int32_t mId : prep.preElimMNodes) emitSingle(mId);
    for (int32_t mId : extraPreLeaves) emitSingle(mId);
    for (int32_t cId : coreOrder) {
        for (int32_t p = prep.coreMemberPtr[cId]; p < prep.coreMemberPtr[cId + 1]; ++p) {
            int32_t mId = prep.coreMemberIds[p];
            emitSingle(mId);
            if (absorbParent[mId]) {
                for (int32_t q = prep.candLeafPtr[mId]; q < prep.candLeafPtr[mId + 1]; ++q) {
                    emitSingle(prep.candLeafIds[q]);
                }
            }
        }
    }
    for (int32_t mId : prep.denseMNodes) emitSingle(mId);

    if (static_cast<int32_t>(initPerm.size()) != n) {
        return NCS_LDL_RETCODE_INTERNAL_ERROR;
    }

    std::vector<int32_t> invInitPerm(static_cast<size_t>(n), -1);
    for (int32_t k = 0; k < n; ++k) invInitPerm[initPerm[k]] = k;

    // Stage 5: Build symmetric ordered pattern pat0 (pure P A P^T or strictly-symmetric hybrid 2x2 completion).
    std::vector<int64_t> pat0Ptr(static_cast<size_t>(n + 1), 0);
    std::vector<int32_t> pat0Ids;

    if (match.num2x2Pairs == 0 || numCompletedPairs == 0) {
        for (int32_t k = 0; k < n; ++k) {
            int32_t oldU = initPerm[k];
            pat0Ptr[k + 1] = pat0Ptr[k] + (input.ptr[oldU + 1] - input.ptr[oldU]);
        }
        pat0Ids.resize(static_cast<size_t>(pat0Ptr[n]));
        pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
            for (int32_t k = lo; k < hi; ++k) {
                int32_t oldU = initPerm[k];
                int64_t dst = pat0Ptr[k];
                for (int64_t p = input.ptr[oldU]; p < input.ptr[oldU + 1]; ++p) {
                    pat0Ids[dst++] = invInitPerm[input.ids[p]];
                }
                std::sort(pat0Ids.begin() + pat0Ptr[k], pat0Ids.begin() + pat0Ptr[k + 1]);
            }
        });
    } else {
        // Strictly-symmetric Hybrid 2x2 Pattern Completion:
        // Define expansion map E(x):
        //   - pairMode[x] == 2 (sym):       E(x) = {x, pairPeer[x]}
        //   - pairMode[x] == 1 && isLiftLow[x]: E(x) = {x, pairPeer[x]}
        //   - otherwise:                    E(x) = {x}
        // Notice: u in E(v) <=> (u == v) or (pairMode[v]==2 && u==peer[v]) or (isLiftLow[v] && u==peer[v]).
        // Define lifted edges: (k, y) in pat0 <=> exists (k0, y0) in A with k in E(k0) and y in E(y0),
        // plus (k, pairPeer[k]) for all completed pairs. Strictly symmetric by construction!
        std::vector<std::vector<int32_t>> rows(static_cast<size_t>(n));
        pool.ParallelFor(0, n, 2048, [&](int32_t lo, int32_t hi) {
            std::vector<int32_t> buf;
            buf.reserve(128);
            for (int32_t k = lo; k < hi; ++k) {
                buf.clear();
                auto collectExpanded = [&](int32_t oldU) {
                    for (int64_t p = input.ptr[oldU]; p < input.ptr[oldU + 1]; ++p) {
                        int32_t y = invInitPerm[input.ids[p]];
                        buf.push_back(y);
                        if (pairMode[y] == 2 || isLiftLow[y]) {
                            buf.push_back(pairPeer[y]);
                        }
                    }
                };
                collectExpanded(initPerm[k]);
                uint8_t mk = pairMode[k];
                if (mk > 0) {
                    int32_t pk = pairPeer[k];
                    buf.push_back(k);
                    buf.push_back(pk);
                    // k in E(pk) iff pairMode[pk] == 2 OR isLiftLow[pk] (i.e. mk == 2 or !isLiftLow[k])
                    if (mk == 2 || !isLiftLow[k]) {
                        collectExpanded(initPerm[pk]);
                    }
                }
                std::sort(buf.begin(), buf.end());
                buf.erase(std::unique(buf.begin(), buf.end()), buf.end());
                rows[k] = buf;
            }
        });
        for (int32_t k = 0; k < n; ++k) {
            pat0Ptr[k + 1] = pat0Ptr[k] + static_cast<int64_t>(rows[k].size());
        }
        pat0Ids.resize(static_cast<size_t>(pat0Ptr[n]));
        pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
            for (int32_t k = lo; k < hi; ++k) {
                if (!rows[k].empty()) {
                    std::memcpy(pat0Ids.data() + pat0Ptr[k], rows[k].data(),
                                rows[k].size() * sizeof(int32_t));
                }
            }
        });
    }

    const int64_t finalPatNnz = pat0Ptr[n];
    // Respect NCSolver's int32 segment capacity validation
    if (finalPatNnz > static_cast<int64_t>(std::numeric_limits<int32_t>::max())) {
        return NCS_LDL_RETCODE_INTERNAL_ERROR;
    }

    // Stage 6: Exact Liu Elimination Tree on pat0 (path compression, O(nnz * alpha(n)))
    std::vector<int32_t> parent0(static_cast<size_t>(n), n);
    std::vector<int32_t> ancestor(static_cast<size_t>(n), -1);
    for (int32_t k = 0; k < n; ++k) {
        for (int64_t p = pat0Ptr[k]; p < pat0Ptr[k + 1]; ++p) {
            int32_t i = pat0Ids[p];
            if (i >= k) break;
            int32_t r = i;
            while (r != -1 && r < k) {
                int32_t nxt = ancestor[r];
                ancestor[r] = k;
                if (nxt == -1) {
                    parent0[r] = k;
                    break;
                }
                r = nxt;
            }
        }
    }

    // Stage 7: Liu's Subtree-Size-Sorted Iterative DFS Post-Order!
    // Guarantees: (1) strict DFS post-order (required by SupernodalLDL), (2) optimal supernode amalgamation,
    // (3) every 2x2 pair (k, k+1) stays strictly adjacent with parent[newK] == newK + 1.
    std::vector<int32_t> subtreeSz(static_cast<size_t>(n), 1);
    for (int32_t i = 0; i < n; ++i) {
        if (parent0[i] < n) subtreeSz[parent0[i]] += subtreeSz[i];
    }

    std::vector<int32_t> childPtr(static_cast<size_t>(n + 2), 0);
    for (int32_t i = 0; i < n; ++i) childPtr[parent0[i] + 1]++;
    for (int32_t i = 0; i <= n; ++i) childPtr[i + 1] += childPtr[i];
    std::vector<int32_t> childIds(static_cast<size_t>(n));
    std::vector<int32_t> childCur = childPtr;
    for (int32_t i = 0; i < n; ++i) {
        childIds[childCur[parent0[i]]++] = i;
    }

    // Sort children by increasing subtree size (heavy chain last), ALWAYS pinning 2x2 partner LAST
    // so invPost[partner] == invPost[u] - 1 unconditionally!
    for (int32_t u = 0; u <= n; ++u) {
        int32_t beg = childPtr[u], end = childPtr[u + 1];
        if (end - beg > 1) {
            std::sort(childIds.begin() + beg, childIds.begin() + end, [&](int32_t a, int32_t b) {
                bool pa = (u < n && pairPeer[u] == a);
                bool pb = (u < n && pairPeer[u] == b);
                if (pa != pb) return !pa;
                if (subtreeSz[a] != subtreeSz[b]) return subtreeSz[a] < subtreeSz[b];
                return a < b;
            });
        }
    }

    std::vector<int32_t> post(static_cast<size_t>(n));
    std::vector<int32_t> invPost(static_cast<size_t>(n));
    std::vector<int32_t> curPos = childPtr;
    std::vector<int32_t> dfsStack;
    dfsStack.reserve(static_cast<size_t>(n));
    int32_t kOut = 0;

    for (int32_t rp = childPtr[n]; rp < childPtr[n + 1]; ++rp) {
        dfsStack.push_back(childIds[rp]);
        while (!dfsStack.empty()) {
            int32_t u = dfsStack.back();
            if (curPos[u] < childPtr[u + 1]) {
                dfsStack.push_back(childIds[curPos[u]++]);
            } else {
                dfsStack.pop_back();
                post[kOut] = u;
                invPost[u] = kOut;
                ++kOut;
            }
        }
    }
    if (kOut != n) return NCS_LDL_RETCODE_INTERNAL_ERROR;

    // Stage 8: Emit final post-ordered result directly into SmoCoreResult (zero extra copy for source integration!)
    out.perm.resize(static_cast<size_t>(n));
    out.invPerm.resize(static_cast<size_t>(n));
    out.parent.resize(static_cast<size_t>(n));
    for (int32_t k = 0; k < n; ++k) {
        int32_t u0 = post[k];
        int32_t oldIdx = initPerm[u0];
        out.perm[k] = oldIdx;
        out.invPerm[oldIdx] = k;
        int32_t p0 = parent0[u0];
        out.parent[k] = (p0 == n) ? n : invPost[p0];
    }
    out.scaleFactors = std::move(match.scaleFactors);

    out.patternPtr.resize(static_cast<size_t>(n + 1));
    out.patternPtr[0] = 0;
    for (int32_t k = 0; k < n; ++k) {
        int32_t u0 = post[k];
        out.patternPtr[k + 1] = out.patternPtr[k] + (pat0Ptr[u0 + 1] - pat0Ptr[u0]);
    }

    out.patternIds.resize(static_cast<size_t>(finalPatNnz));
    pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
        for (int32_t k = lo; k < hi; ++k) {
            int32_t u0 = post[k];
            int64_t dst = out.patternPtr[k];
            for (int64_t p = pat0Ptr[u0]; p < pat0Ptr[u0 + 1]; ++p) {
                out.patternIds[dst++] = invPost[pat0Ids[p]];
            }
            std::sort(out.patternIds.begin() + out.patternPtr[k],
                      out.patternIds.begin() + out.patternPtr[k + 1]);
        }
    });

    return NCS_LDL_RETCODE_SUCCESS;
}

// Pack SmoCoreResult into a single 8-byte-aligned malloc block for the C ABI (.so bypass plugin).
// Uses placement new (zero std::memset).
inline int PackSmoResultToAbi(const SmoCoreResult& core, NcsLdlSmoResult** out) {
    if (!out) return NCS_LDL_RETCODE_INTERNAL_ERROR;
    *out = nullptr;

    const int32_t n = core.n;
    const int64_t finalPatNnz = core.patternPtr.empty() ? 0 : core.patternPtr.back();
    if (n < 0 || finalPatNnz < 0 ||
        static_cast<int32_t>(core.perm.size()) != n ||
        static_cast<int32_t>(core.parent.size()) != n ||
        static_cast<int32_t>(core.scaleFactors.size()) != n ||
        static_cast<int32_t>(core.patternPtr.size()) != n + 1 ||
        static_cast<int64_t>(core.patternIds.size()) != finalPatNnz) {
        return NCS_LDL_RETCODE_INTERNAL_ERROR;
    }

    size_t off = AlignUp8(sizeof(NcsLdlSmoResult));
    size_t offPerm = off;    off = AlignUp8(off + static_cast<size_t>(n) * sizeof(int32_t));
    size_t offParent = off;  off = AlignUp8(off + static_cast<size_t>(n) * sizeof(int32_t));
    size_t offScale = off;   off = AlignUp8(off + static_cast<size_t>(n) * sizeof(double));
    size_t offPatPtr = off;  off = AlignUp8(off + static_cast<size_t>(n + 1) * sizeof(int64_t));
    size_t offPatIds = off;  off = AlignUp8(off + static_cast<size_t>(finalPatNnz) * sizeof(int32_t));

    void* block = std::malloc(off);
    if (!block) return NCS_LDL_RETCODE_INTERNAL_ERROR;
    auto* res = new (block) NcsLdlSmoResult{};
    auto* base = reinterpret_cast<uint8_t*>(block);
    auto* permOut = reinterpret_cast<int32_t*>(base + offPerm);
    auto* parentOut = reinterpret_cast<int32_t*>(base + offParent);
    auto* scaleOut = reinterpret_cast<double*>(base + offScale);
    auto* patPtrOut = reinterpret_cast<int64_t*>(base + offPatPtr);
    auto* patIdsOut = reinterpret_cast<int32_t*>(base + offPatIds);

    if (n > 0) {
        std::memcpy(permOut, core.perm.data(), static_cast<size_t>(n) * sizeof(int32_t));
        std::memcpy(parentOut, core.parent.data(), static_cast<size_t>(n) * sizeof(int32_t));
        std::memcpy(scaleOut, core.scaleFactors.data(), static_cast<size_t>(n) * sizeof(double));
    }
    std::memcpy(patPtrOut, core.patternPtr.data(), static_cast<size_t>(n + 1) * sizeof(int64_t));
    if (finalPatNnz > 0) {
        std::memcpy(patIdsOut, core.patternIds.data(), static_cast<size_t>(finalPatNnz) * sizeof(int32_t));
    }

    res->magic = NCS_LDL_SMO_MAGIC;
    res->version = NCS_LDL_SMO_VERSION;
    res->n = n;
    res->perm = permOut;
    res->parent = parentOut;
    res->scaleFactors = scaleOut;
    res->patternNnz = finalPatNnz;
    res->patternPtr = patPtrOut;
    res->patternIds = patIdsOut;
    res->_mem = block;
    res->_memBytes = static_cast<uint64_t>(off);

    *out = res;
    return NCS_LDL_RETCODE_SUCCESS;
}

// External C ABI entry wrapper (calls RunSmoCore + PackSmoResultToAbi; never accesses ctx->reserved[]).
inline int RunExternalSmo(const NcsLdlSmoInput* input, NcsLdlSmoResult** out,
                          const NcsLdlSmoContext* ctx,
                          const SmoOptions& baseOpts = SmoOptions{}) {
    if (!out) return NCS_LDL_RETCODE_INTERNAL_ERROR;
    *out = nullptr;
    if (!input || !ctx) return NCS_LDL_RETCODE_INTERNAL_ERROR;
    if (input->magic != NCS_LDL_SMO_MAGIC || input->version != NCS_LDL_SMO_VERSION ||
        input->scalarType != NCS_LDL_SMO_SCALAR_REAL_DOUBLE) {
        return NCS_LDL_RETCODE_NOT_IMPLEMENTED;
    }

    SmoInputView view{};
    view.n = input->n;
    view.nnz = input->nnz;
    view.ptr = input->ptr;
    view.ids = input->ids;
    view.val = input->val;

    SmoOptions opts = baseOpts;
    opts.numThreads = (ctx->numThreads > 0) ? ctx->numThreads : 1;
    opts.deterministic = (ctx->deterministic != 0);

    SmoCoreResult core;
    int rc = RunSmoCore(view, opts, core);
    if (rc != NCS_LDL_RETCODE_SUCCESS) return rc;
    return PackSmoResultToAbi(core, out);
}

}  // namespace ncs_ext_smo

#endif  // NCS_EXT_SMO_DRIVER_HPP
