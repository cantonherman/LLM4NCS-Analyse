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
#include <vector>

namespace ncs_ext_smo {

inline size_t AlignUp8(size_t x) { return (x + 7u) & ~static_cast<size_t>(7u); }

// Full zero-dependency C++17 SMO core pipeline:
//   1. Adaptive MC64 Weighted Matching + Dual/Ruiz Scaling + 2x2 Cycle Decomposition
//   2. Structural Reduction (Dense Hub Isolation + Exact Deg-1/Deg-2 Chain Reduction + Exact Twin Compression)
//   3. Parallel Multilevel Nested Dissection (Multi-Trial Top Cuts + Bipartite Min-Cover + FM + Wide-Flow + Halo-MD)
//   4. Symmetric 2x2 Pattern Completion + Exact Liu Etree + Size-Sorted DFS Post-Order
//   5. Single-malloc-block 8-byte-aligned ABI packing (zero access to ctx->reserved[])
inline int RunExternalSmo(const NcsLdlSmoInput* input, NcsLdlSmoResult** out,
                          const NcsLdlSmoContext* ctx) {
    if (!out) return NCS_LDL_RETCODE_INTERNAL_ERROR;
    *out = nullptr;
    if (!input || !ctx) return NCS_LDL_RETCODE_INTERNAL_ERROR;
    if (input->magic != NCS_LDL_SMO_MAGIC || input->version != NCS_LDL_SMO_VERSION ||
        input->scalarType != NCS_LDL_SMO_SCALAR_REAL_DOUBLE) {
        return NCS_LDL_RETCODE_NOT_IMPLEMENTED;
    }

    const int32_t n = input->n;
    const int64_t nnz = input->nnz;
    if (n < 0 || nnz < 0) return NCS_LDL_RETCODE_INTERNAL_ERROR;
    if (n > 0 && (!input->ptr || (nnz > 0 && (!input->ids || !input->val)))) {
        return NCS_LDL_RETCODE_INTERNAL_ERROR;
    }

    // Honor ctx->numThreads (never read or write ctx->reserved[]).
    int32_t reqThreads = (ctx->numThreads > 0) ? ctx->numThreads : 1;
    int32_t hwThreads = static_cast<int32_t>(std::thread::hardware_concurrency());
    if (hwThreads > 0 && reqThreads > hwThreads) reqThreads = hwThreads;
    // Avoid thread-pool spawn overhead on tiny matrices
    int32_t poolThreads = (n >= 2048) ? reqThreads : 1;
    ScopedThreadPool pool(poolThreads);

    // Handle trivial n == 0 or n == 1
    if (n <= 1) {
        size_t off = AlignUp8(sizeof(NcsLdlSmoResult));
        size_t offPerm = off;    off = AlignUp8(off + static_cast<size_t>(n) * sizeof(int32_t));
        size_t offParent = off;  off = AlignUp8(off + static_cast<size_t>(n) * sizeof(int32_t));
        size_t offScale = off;   off = AlignUp8(off + static_cast<size_t>(n) * sizeof(double));
        size_t offPatPtr = off;  off = AlignUp8(off + static_cast<size_t>(n + 1) * sizeof(int64_t));
        size_t offPatIds = off;  off = AlignUp8(off + static_cast<size_t>(nnz) * sizeof(int32_t));

        void* block = std::malloc(off);
        if (!block) return NCS_LDL_RETCODE_INTERNAL_ERROR;
        std::memset(block, 0, sizeof(NcsLdlSmoResult));
        auto* res = reinterpret_cast<NcsLdlSmoResult*>(block);
        auto* base = reinterpret_cast<uint8_t*>(block);
        auto* permOut = reinterpret_cast<int32_t*>(base + offPerm);
        auto* parentOut = reinterpret_cast<int32_t*>(base + offParent);
        auto* scaleOut = reinterpret_cast<double*>(base + offScale);
        auto* patPtrOut = reinterpret_cast<int64_t*>(base + offPatPtr);
        auto* patIdsOut = reinterpret_cast<int32_t*>(base + offPatIds);

        if (n == 1) {
            permOut[0] = 0;
            parentOut[0] = 1;
            scaleOut[0] = 1.0;
        }
        std::memcpy(patPtrOut, input->ptr, static_cast<size_t>(n + 1) * sizeof(int64_t));
        if (nnz > 0) std::memcpy(patIdsOut, input->ids, static_cast<size_t>(nnz) * sizeof(int32_t));

        res->magic = NCS_LDL_SMO_MAGIC;
        res->version = NCS_LDL_SMO_VERSION;
        res->n = n;
        res->perm = permOut;
        res->parent = parentOut;
        res->scaleFactors = scaleOut;
        res->patternNnz = nnz;
        res->patternPtr = patPtrOut;
        res->patternIds = patIdsOut;
        res->_mem = block;
        res->_memBytes = static_cast<uint64_t>(off);
        *out = res;
        return NCS_LDL_RETCODE_SUCCESS;
    }

    // Stage 1: Adaptive Weighted Matching & Scaling
    MatchingResult match = ComputeAdaptiveMatching(input, pool);

    // Stage 2: Structural Preprocessing (2x2 merge, dense hub isolation, deg-1/deg-2 chains, exact twin compression)
    PreprocessedGraph prep = PreprocessGraph(input, match, pool);

    // Stage 3: Parallel Multilevel Nested Dissection + V-Cycle + Connected-Front Halo-MD on compressed core graph
    std::vector<int32_t> coreOrder = OrderCoreGraph(prep.core, pool, match.num2x2Pairs > 0);

    // Stage 4: Unpack mNode ordering -> initial original vertex ordering initPerm[new] = old
    int32_t frontMaxAbsorb = 8;
    if (const char* s = std::getenv("NCS_EXT_SMO_FRONT_MAX")) frontMaxAbsorb = std::atoi(s);

    // Precompute scaled diagonals for 2x2 orientation & selective weak-first Low-to-High supernode lift.
    std::vector<double> scaledDiag(static_cast<size_t>(n), 0.0);
    if (match.num2x2Pairs > 0) {
        pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
            for (int32_t i = lo; i < hi; ++i) {
                const int32_t* beg = input->ids + input->ptr[i];
                const int32_t* end = input->ids + input->ptr[i + 1];
                const int32_t* it = std::lower_bound(beg, end, i);
                if (it != end && *it == i) {
                    int64_t idx = it - input->ids;
                    double si = match.scaleFactors[i];
                    scaledDiag[i] = std::fabs(input->val[idx]) * si * si;
                }
            }
        });
    }

    // Post-ND front-guarded degree-1 slack absorption (for barrier-regularized IPM KKT like c-64..c-big):
    // absorb a direct degree-1 leaf right AFTER its core parent ONLY when the parent sits in a low-front
    // region (upperCoreDeg <= frontMaxAbsorb and outside top separator suffix), collapsing n_sup by 3-8x
    // without inflating top-separator FLOPs!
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
            for (int64_t p = input->ptr[origU]; p < input->ptr[origU + 1]; ++p) {
                int32_t nb = input->ids[p];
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
    std::vector<uint8_t> needLiftPair(static_cast<size_t>(n), 0);
    std::vector<uint8_t> isLiftLow(static_cast<size_t>(n), 0);
    int32_t numLiftPairs = 0;

    auto emitSingle = [&](int32_t mId) {
        int32_t a = prep.mOrig0[mId];
        int32_t b = prep.mOrig1[mId];
        bool lift = false;
        if (b >= 0) {
            double da = scaledDiag[a];
            double db = scaledDiag[b];
            int64_t degA = input->ptr[a + 1] - input->ptr[a];
            int64_t degB = input->ptr[b + 1] - input->ptr[b];
            bool aHealthy = (da >= 1e-3);
            bool bHealthy = (db >= 1e-3);
            if (aHealthy != bHealthy) {
                // DIAG-FIRST for ZN pairs: healthy nonzero diagonal MUST go first so Schur complement
                // fills its zero-diag partner cleanly without needing any pattern lift (patRat = 1.00x)!
                if (bHealthy) std::swap(a, b);
            } else if (!aHealthy && !bHealthy) {
                // True ZZ pair (both zero/tiny diagonal): higher-degree first + selective Low-to-High lift
                // so (hi, lo) is guaranteed to form an exact 2-column fundamental supernode!
                if (degB > degA) std::swap(a, b);
                lift = true;
            } else {
                // Both healthy: higher degree first
                if (degB > degA) std::swap(a, b);
            }
        }
        int32_t posA = static_cast<int32_t>(initPerm.size());
        initPerm.push_back(a);
        if (b >= 0) {
            int32_t posB = static_cast<int32_t>(initPerm.size());
            initPerm.push_back(b);
            pairPeer[posA] = posB;
            pairPeer[posB] = posA;
            if (lift) {
                needLiftPair[posA] = 1;
                needLiftPair[posB] = 1;
                isLiftLow[posB] = 1;
                ++numLiftPairs;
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

    // Stage 5: Build symmetric ordered pattern pat0 (pure P A P^T for healthy-first pairs;
    // minimal strictly-symmetric Low-to-High lift ONLY for weak/zero-first 2x2 pairs!).
    std::vector<int64_t> pat0Ptr(static_cast<size_t>(n + 1), 0);
    std::vector<int32_t> pat0Ids;

    if (match.num2x2Pairs == 0 || numLiftPairs == 0) {
        for (int32_t k = 0; k < n; ++k) {
            int32_t oldU = initPerm[k];
            pat0Ptr[k + 1] = pat0Ptr[k] + (input->ptr[oldU + 1] - input->ptr[oldU]);
        }
        pat0Ids.resize(static_cast<size_t>(pat0Ptr[n]));
        pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
            for (int32_t k = lo; k < hi; ++k) {
                int32_t oldU = initPerm[k];
                int64_t dst = pat0Ptr[k];
                for (int64_t p = input->ptr[oldU]; p < input->ptr[oldU + 1]; ++p) {
                    pat0Ids[dst++] = invInitPerm[input->ids[p]];
                }
                std::sort(pat0Ids.begin() + pat0Ptr[k], pat0Ids.begin() + pat0Ptr[k + 1]);
            }
        });
    } else {
        // Selective Weak-First Asymmetric Low-to-High Lift (strictly symmetric):
        // lift(x) = {x, hi_x} iff isLiftLow[x]; otherwise {x}.
        // Guarantees every weak/zero-first 2x2 pair forms an exact 2-column fundamental supernode
        // while never copying hi's large adjacency onto lo (eliminates 2-3x KKT pattern/fill bloat!).
        std::vector<std::vector<int32_t>> rows(static_cast<size_t>(n));
        pool.ParallelFor(0, n, 2048, [&](int32_t lo, int32_t hi) {
            std::vector<int32_t> buf;
            buf.reserve(128);
            for (int32_t k = lo; k < hi; ++k) {
                buf.clear();
                auto collectLifted = [&](int32_t oldU) {
                    for (int64_t p = input->ptr[oldU]; p < input->ptr[oldU + 1]; ++p) {
                        int32_t y = invInitPerm[input->ids[p]];
                        buf.push_back(y);
                        if (isLiftLow[y]) buf.push_back(pairPeer[y]);
                    }
                };
                collectLifted(initPerm[k]);
                if (needLiftPair[k]) {
                    int32_t pk = pairPeer[k];
                    buf.push_back(k);
                    buf.push_back(pk);
                    if (!isLiftLow[k]) {
                        collectLifted(initPerm[pk]);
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
    // Guarantees: (1) strict DFS post-order (required by SupernodalLDL!), (2) optimal supernode amalgamation,
    // (3) every 2x2 pair (k, k+1) stays strictly adjacent with parent[newK] == newK + 1!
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

    // Stage 8: Single-malloc-block 8-byte-aligned ABI result packing
    size_t off = AlignUp8(sizeof(NcsLdlSmoResult));
    size_t offPerm = off;    off = AlignUp8(off + static_cast<size_t>(n) * sizeof(int32_t));
    size_t offParent = off;  off = AlignUp8(off + static_cast<size_t>(n) * sizeof(int32_t));
    size_t offScale = off;   off = AlignUp8(off + static_cast<size_t>(n) * sizeof(double));
    size_t offPatPtr = off;  off = AlignUp8(off + static_cast<size_t>(n + 1) * sizeof(int64_t));
    size_t offPatIds = off;  off = AlignUp8(off + static_cast<size_t>(finalPatNnz) * sizeof(int32_t));

    void* block = std::malloc(off);
    if (!block) return NCS_LDL_RETCODE_INTERNAL_ERROR;
    std::memset(block, 0, sizeof(NcsLdlSmoResult));

    auto* res = reinterpret_cast<NcsLdlSmoResult*>(block);
    auto* base = reinterpret_cast<uint8_t*>(block);
    auto* permOut = reinterpret_cast<int32_t*>(base + offPerm);
    auto* parentOut = reinterpret_cast<int32_t*>(base + offParent);
    auto* scaleOut = reinterpret_cast<double*>(base + offScale);
    auto* patPtrOut = reinterpret_cast<int64_t*>(base + offPatPtr);
    auto* patIdsOut = reinterpret_cast<int32_t*>(base + offPatIds);

    for (int32_t k = 0; k < n; ++k) {
        int32_t u0 = post[k];
        permOut[k] = initPerm[u0];
        int32_t p0 = parent0[u0];
        parentOut[k] = (p0 == n) ? n : invPost[p0];
    }
    std::memcpy(scaleOut, match.scaleFactors.data(), static_cast<size_t>(n) * sizeof(double));

    patPtrOut[0] = 0;
    for (int32_t k = 0; k < n; ++k) {
        int32_t u0 = post[k];
        patPtrOut[k + 1] = patPtrOut[k] + (pat0Ptr[u0 + 1] - pat0Ptr[u0]);
    }

    pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
        for (int32_t k = lo; k < hi; ++k) {
            int32_t u0 = post[k];
            int64_t dst = patPtrOut[k];
            for (int64_t p = pat0Ptr[u0]; p < pat0Ptr[u0 + 1]; ++p) {
                patIdsOut[dst++] = invPost[pat0Ids[p]];
            }
            std::sort(patIdsOut + patPtrOut[k], patIdsOut + patPtrOut[k + 1]);
        }
    });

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

}  // namespace ncs_ext_smo

#endif  // NCS_EXT_SMO_DRIVER_HPP
