#ifndef NCS_EXT_SMO_PREPROCESS_HPP
#define NCS_EXT_SMO_PREPROCESS_HPP

#include "NcsLdlSmoExport.h"
#include "smo_matching.hpp"
#include "smo_types.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <vector>

namespace ncs_ext_smo {

struct PreprocessedGraph {
    int32_t nM = 0;
    std::vector<int32_t> mOrig0;
    std::vector<int32_t> mOrig1;  // -1 if 1x1

    std::vector<int32_t> preElimMNodes;
    std::vector<int32_t> denseMNodes;

    WeightedGraph core;
    std::vector<int32_t> coreMemberPtr;  // core.n + 1
    std::vector<int32_t> coreMemberIds;
    // Direct degree-1 slack leaves (when num2x2Pairs==0) held out for post-ND front-guarded absorption.
    std::vector<int32_t> candLeafPtr;    // nM + 1
    std::vector<int32_t> candLeafIds;
};

inline PreprocessedGraph PreprocessGraph(const NcsLdlSmoInput* input,
                                         const MatchingResult& match,
                                         ScopedThreadPool& pool) {
    const int32_t n = input->n;
    const int64_t* inPtr = input->ptr;
    const int32_t* inIds = input->ids;

    PreprocessedGraph out;
    if (n <= 0) return out;

    // Step 1: Collapse 2x2 matched pairs into atomic mNodes (weight 1 or 2).
    std::vector<int32_t> origToM(static_cast<size_t>(n), -1);
    out.mOrig0.reserve(static_cast<size_t>(n));
    out.mOrig1.reserve(static_cast<size_t>(n));
    for (int32_t i = 0; i < n; ++i) {
        if (origToM[i] != -1) continue;
        int32_t j = match.partner[i];
        int32_t id = static_cast<int32_t>(out.mOrig0.size());
        if (j != i && j > i && match.partner[j] == i) {
            origToM[i] = id;
            origToM[j] = id;
            out.mOrig0.push_back(i);
            out.mOrig1.push_back(j);
        } else {
            origToM[i] = id;
            out.mOrig0.push_back(i);
            out.mOrig1.push_back(-1);
        }
    }
    const int32_t nM = static_cast<int32_t>(out.mOrig0.size());
    out.nM = nM;

    std::vector<int32_t> mWeight(static_cast<size_t>(nM), 1);
    for (int32_t u = 0; u < nM; ++u) mWeight[u] = (out.mOrig1[u] >= 0) ? 2 : 1;

    std::vector<int64_t> mPtr(static_cast<size_t>(nM + 1), 0);
    std::vector<int32_t> mAdj;

    if (match.num2x2Pairs == 0) {
        for (int32_t i = 0; i < n; ++i) {
            int64_t cnt = inPtr[i + 1] - inPtr[i];
            const int32_t* beg = inIds + inPtr[i];
            const int32_t* end = inIds + inPtr[i + 1];
            const int32_t* it = std::lower_bound(beg, end, i);
            if (it != end && *it == i) --cnt;
            mPtr[i + 1] = mPtr[i] + cnt;
        }
        mAdj.resize(static_cast<size_t>(mPtr[nM]));
        pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
            for (int32_t i = lo; i < hi; ++i) {
                int64_t dst = mPtr[i];
                for (int64_t p = inPtr[i]; p < inPtr[i + 1]; ++p) {
                    int32_t j = inIds[p];
                    if (j != i) mAdj[dst++] = j;
                }
            }
        });
    } else {
        std::vector<int32_t> tmp;
        tmp.reserve(256);
        mAdj.reserve(static_cast<size_t>(input->nnz));
        for (int32_t u = 0; u < nM; ++u) {
            tmp.clear();
            int32_t a = out.mOrig0[u];
            for (int64_t p = inPtr[a]; p < inPtr[a + 1]; ++p) {
                int32_t nb = origToM[inIds[p]];
                if (nb != u) tmp.push_back(nb);
            }
            int32_t b = out.mOrig1[u];
            if (b >= 0) {
                for (int64_t p = inPtr[b]; p < inPtr[b + 1]; ++p) {
                    int32_t nb = origToM[inIds[p]];
                    if (nb != u) tmp.push_back(nb);
                }
            }
            std::sort(tmp.begin(), tmp.end());
            tmp.erase(std::unique(tmp.begin(), tmp.end()), tmp.end());
            mAdj.insert(mAdj.end(), tmp.begin(), tmp.end());
            mPtr[u + 1] = static_cast<int64_t>(mAdj.size());
        }
    }

    // Step 2: Detect and isolate extreme dense hubs (arrowheads: boyd1/boyd2/cond-mat/mouse_gene).
    std::vector<int32_t> mDeg(static_cast<size_t>(nM), 0);
    int64_t totalDeg = 0;
    for (int32_t u = 0; u < nM; ++u) {
        mDeg[u] = static_cast<int32_t>(mPtr[u + 1] - mPtr[u]);
        totalDeg += mDeg[u];
    }
    const double avgDeg = static_cast<double>(totalDeg) / std::max<int32_t>(1, nM);
    const int32_t denseThresh = std::max<int32_t>(
        128, std::max<int32_t>(static_cast<int32_t>(3.0 * std::sqrt(static_cast<double>(nM))),
                               static_cast<int32_t>(16.0 * avgDeg)));

    // state: 0 = active, 1 = dense hub, 2 = peeled deg-0/1, 3 = reduced deg-2 chain
    std::vector<uint8_t> state(static_cast<size_t>(nM), 0);
    std::vector<int32_t> denseCand;
    for (int32_t u = 0; u < nM; ++u) {
        if (mDeg[u] > denseThresh) denseCand.push_back(u);
    }
    if (!denseCand.empty() && static_cast<int32_t>(denseCand.size()) <= std::max<int32_t>(128, nM / 200)) {
        std::sort(denseCand.begin(), denseCand.end(), [&](int32_t a, int32_t b) {
            return (mDeg[a] != mDeg[b]) ? (mDeg[a] < mDeg[b]) : (a < b);
        });
        for (int32_t u : denseCand) state[u] = 1;
        out.denseMNodes = std::move(denseCand);
    }

    // Step 3: Exact degree-0 & iterative degree-1 tree peeling (zero fill-in!).
    std::vector<int32_t> liveDeg(static_cast<size_t>(nM), 0);
    std::vector<int32_t> xorNbr(static_cast<size_t>(nM), 0);
    std::vector<int32_t> peelQueue;
    peelQueue.reserve(static_cast<size_t>(nM / 8 + 64));

    for (int32_t u = 0; u < nM; ++u) {
        if (state[u] != 0) continue;
        int32_t d = 0;
        int32_t xr = 0;
        for (int64_t p = mPtr[u]; p < mPtr[u + 1]; ++p) {
            int32_t v = mAdj[p];
            if (state[v] == 0) {
                ++d;
                xr ^= v;
            }
        }
        liveDeg[u] = d;
        xorNbr[u] = xr;
        if (d <= 1) peelQueue.push_back(u);
    }

    std::vector<int32_t> peeledParent(static_cast<size_t>(nM), -1);
    std::vector<int32_t> directLeafCnt(static_cast<size_t>(nM), 0);

    size_t qHead = 0;
    while (qHead < peelQueue.size()) {
        int32_t u = peelQueue[qHead++];
        if (state[u] != 0) continue;
        state[u] = 2;
        int32_t par = -1;
        if (liveDeg[u] == 1) {
            int32_t v = xorNbr[u];
            if (v >= 0 && v < nM && state[v] == 0) {
                par = v;
                xorNbr[v] ^= u;
                --liveDeg[v];
                if (liveDeg[v] <= 1) peelQueue.push_back(v);
            }
        }
        if (match.num2x2Pairs == 0 && par >= 0 && mDeg[u] == 1 && mWeight[u] == 1) {
            peeledParent[u] = par;
            directLeafCnt[par]++;
        }
        out.preElimMNodes.push_back(u);
    }

    out.candLeafPtr.assign(static_cast<size_t>(nM + 1), 0);
    if (match.num2x2Pairs == 0) {
        std::vector<std::vector<int32_t>> att(static_cast<size_t>(nM));
        std::vector<int32_t> keptPre;
        keptPre.reserve(out.preElimMNodes.size());
        for (int32_t u : out.preElimMNodes) {
            int32_t par = peeledParent[u];
            if (par >= 0 && state[par] == 0 && liveDeg[par] >= 2 && directLeafCnt[par] <= 2) {
                att[par].push_back(u);
            } else {
                keptPre.push_back(u);
            }
        }
        out.preElimMNodes.swap(keptPre);
        for (int32_t i = 0; i < nM; ++i) {
            out.candLeafPtr[i + 1] = out.candLeafPtr[i] + static_cast<int32_t>(att[i].size());
        }
        out.candLeafIds.reserve(static_cast<size_t>(out.candLeafPtr[nM]));
        for (int32_t i = 0; i < nM; ++i) {
            for (int32_t u : att[i]) out.candLeafIds.push_back(u);
        }
    }

    // Step 4: Exact degree-2 chain reduction (sequential elimination -> minimal fill + huge supernodes!).
    int32_t deg2Count = 0;
    int32_t activeCount = 0;
    for (int32_t u = 0; u < nM; ++u) {
        if (state[u] == 0) {
            ++activeCount;
            if (liveDeg[u] == 2) ++deg2Count;
        }
    }

    std::vector<std::pair<int32_t, int32_t>> virtualEdges;
    if (deg2Count >= 32 && activeCount > 0) {
        std::vector<int32_t> n2a(static_cast<size_t>(nM), -1);
        std::vector<int32_t> n2b(static_cast<size_t>(nM), -1);
        for (int32_t u = 0; u < nM; ++u) {
            if (state[u] == 0 && liveDeg[u] == 2) {
                int32_t a = -1, b = -1;
                for (int64_t p = mPtr[u]; p < mPtr[u + 1]; ++p) {
                    int32_t v = mAdj[p];
                    if (state[v] == 0) {
                        if (a == -1) a = v;
                        else { b = v; break; }
                    }
                }
                n2a[u] = a;
                n2b[u] = b;
            }
        }

        // Balanced binary-tree chain elimination down to chunk size B:
        // avoids both relaxSupernodes 164x164 zero-panel bloat (pure sequential) and 660K singleton supernodes (pure bisection).
        auto emitChainBalanced = [](const std::vector<int32_t>& chain, int32_t leafChunk,
                                    std::vector<int32_t>& dst) {
            auto rec = [&](auto& self, int32_t lo, int32_t hi) -> void {
                int32_t len = hi - lo;
                if (len <= 0) return;
                if (len <= leafChunk) {
                    for (int32_t i = lo; i < hi; ++i) dst.push_back(chain[i]);
                    return;
                }
                int32_t mid = lo + len / 2;
                self(self, lo, mid);
                self(self, mid + 1, hi);
                dst.push_back(chain[mid]);
            };
            rec(rec, 0, static_cast<int32_t>(chain.size()));
        };
        int32_t chainLeafChunk = 16;
        if (const char* envB = std::getenv("NCS_EXT_SMO_CHAIN_B")) {
            int32_t v = std::atoi(envB);
            if (v >= 1 && v <= 256) chainLeafChunk = v;
        }

        std::vector<int32_t> chainBuf;
        chainBuf.reserve(256);
        for (int32_t junc = 0; junc < nM; ++junc) {
            if (state[junc] != 0 || liveDeg[junc] == 2) continue;
            for (int64_t p = mPtr[junc]; p < mPtr[junc + 1]; ++p) {
                int32_t nxt = mAdj[p];
                if (state[nxt] != 0 || liveDeg[nxt] != 2) continue;
                chainBuf.clear();
                int32_t prev = junc;
                int32_t cur = nxt;
                while (state[cur] == 0 && liveDeg[cur] == 2) {
                    state[cur] = 3;
                    chainBuf.push_back(cur);
                    int32_t other = (n2a[cur] == prev) ? n2b[cur] : n2a[cur];
                    prev = cur;
                    cur = other;
                }
                emitChainBalanced(chainBuf, chainLeafChunk, out.preElimMNodes);
                if (cur != junc && cur >= 0 && state[cur] == 0) {
                    virtualEdges.emplace_back(junc, cur);
                }
            }
        }

        // Pure degree-2 cycles: keep lowest vertex as core anchor, eliminate rest with balanced chunks
        for (int32_t u = 0; u < nM; ++u) {
            if (state[u] != 0 || liveDeg[u] != 2) continue;
            chainBuf.clear();
            int32_t prev = u;
            int32_t cur = n2a[u];
            while (cur != u && state[cur] == 0 && liveDeg[cur] == 2) {
                state[cur] = 3;
                chainBuf.push_back(cur);
                int32_t other = (n2a[cur] == prev) ? n2b[cur] : n2a[cur];
                prev = cur;
                cur = other;
            }
            emitChainBalanced(chainBuf, chainLeafChunk, out.preElimMNodes);
        }
    }

    // Step 5: Build compact reduced active graph G_red.
    std::vector<int32_t> mToRed(static_cast<size_t>(nM), -1);
    std::vector<int32_t> redToM;
    redToM.reserve(static_cast<size_t>(activeCount));
    for (int32_t u = 0; u < nM; ++u) {
        if (state[u] == 0) {
            mToRed[u] = static_cast<int32_t>(redToM.size());
            redToM.push_back(u);
        }
    }
    const int32_t nRed = static_cast<int32_t>(redToM.size());
    if (nRed == 0) {
        out.core.n = 0;
        out.core.ptr.assign(1, 0);
        out.coreMemberPtr.assign(1, 0);
        return out;
    }

    std::vector<int64_t> rPtr(static_cast<size_t>(nRed + 1), 0);
    for (int32_t ru = 0; ru < nRed; ++ru) {
        int32_t u = redToM[ru];
        int64_t cnt = 0;
        for (int64_t p = mPtr[u]; p < mPtr[u + 1]; ++p) {
            if (mToRed[mAdj[p]] >= 0) ++cnt;
        }
        rPtr[ru + 1] = cnt;
    }
    for (const auto& e : virtualEdges) {
        int32_t ra = mToRed[e.first];
        int32_t rb = mToRed[e.second];
        if (ra >= 0 && rb >= 0 && ra != rb) {
            rPtr[ra + 1]++;
            rPtr[rb + 1]++;
        }
    }
    for (int32_t i = 0; i < nRed; ++i) rPtr[i + 1] += rPtr[i];
    std::vector<int32_t> rAdj(static_cast<size_t>(rPtr[nRed]));
    std::vector<int64_t> rCur = rPtr;

    for (int32_t ru = 0; ru < nRed; ++ru) {
        int32_t u = redToM[ru];
        int64_t dst = rCur[ru];
        for (int64_t p = mPtr[u]; p < mPtr[u + 1]; ++p) {
            int32_t rv = mToRed[mAdj[p]];
            if (rv >= 0) rAdj[dst++] = rv;
        }
        rCur[ru] = dst;
    }
    for (const auto& e : virtualEdges) {
        int32_t ra = mToRed[e.first];
        int32_t rb = mToRed[e.second];
        if (ra >= 0 && rb >= 0 && ra != rb) {
            rAdj[rCur[ra]++] = rb;
            rAdj[rCur[rb]++] = ra;
        }
    }

    if (!virtualEdges.empty()) {
        std::vector<int64_t> newPtr(static_cast<size_t>(nRed + 1), 0);
        std::vector<int32_t> newAdj;
        newAdj.reserve(rAdj.size());
        for (int32_t ru = 0; ru < nRed; ++ru) {
            auto beg = rAdj.begin() + rPtr[ru];
            auto end = rAdj.begin() + rPtr[ru + 1];
            std::sort(beg, end);
            auto uniqEnd = std::unique(beg, end);
            newAdj.insert(newAdj.end(), beg, uniqEnd);
            newPtr[ru + 1] = static_cast<int64_t>(newAdj.size());
        }
        rPtr.swap(newPtr);
        rAdj.swap(newAdj);
    }

    // Step 6: Exact Twin (Closed-Neighborhood Indistinguishable Vertex) Compression!
    std::vector<uint64_t> h1(static_cast<size_t>(nRed));
    std::vector<uint64_t> h2(static_cast<size_t>(nRed));
    pool.ParallelFor(0, nRed, 4096, [&](int32_t lo, int32_t hi) {
        for (int32_t u = lo; u < hi; ++u) {
            uint64_t x1 = HashU64(static_cast<uint64_t>(u));
            uint64_t x2 = static_cast<uint64_t>(u) * 0x9e3779b97f4a7c15ULL;
            for (int64_t p = rPtr[u]; p < rPtr[u + 1]; ++p) {
                uint64_t v = static_cast<uint64_t>(rAdj[p]);
                x1 ^= HashU64(v);
                x2 += v * 0x9e3779b97f4a7c15ULL;
            }
            h1[u] = x1;
            h2[u] = x2;
        }
    });

    std::vector<int32_t> order(static_cast<size_t>(nRed));
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int32_t a, int32_t b) {
        int64_t da = rPtr[a + 1] - rPtr[a];
        int64_t db = rPtr[b + 1] - rPtr[b];
        if (da != db) return da < db;
        if (h1[a] != h1[b]) return h1[a] < h1[b];
        if (h2[a] != h2[b]) return h2[a] < h2[b];
        return a < b;
    });

    int32_t estUnique = 1;
    for (int32_t i = 1; i < nRed; ++i) {
        int32_t a = order[i - 1], b = order[i];
        if ((rPtr[a + 1] - rPtr[a]) != (rPtr[b + 1] - rPtr[b]) || h1[a] != h1[b] || h2[a] != h2[b]) {
            ++estUnique;
        }
    }

    if (estUnique < static_cast<int32_t>(0.92 * nRed)) {
        auto closedNbrEqual = [&](int32_t a, int32_t b) -> bool {
            int64_t pa = rPtr[a], ea = rPtr[a + 1];
            int64_t pb = rPtr[b], eb = rPtr[b + 1];
            if ((ea - pa) != (eb - pb)) return false;
            bool usedA = false, usedB = false;
            auto nextA = [&]() -> int32_t {
                if (!usedA && (pa == ea || a < rAdj[pa])) { usedA = true; return a; }
                return rAdj[pa++];
            };
            auto nextB = [&]() -> int32_t {
                if (!usedB && (pb == eb || b < rAdj[pb])) { usedB = true; return b; }
                return rAdj[pb++];
            };
            int64_t total = (ea - pa) + 1;
            for (int64_t k = 0; k < total; ++k) {
                if (nextA() != nextB()) return false;
            }
            return true;
        };

        std::vector<int32_t> redToCore(static_cast<size_t>(nRed), -1);
        std::vector<int32_t> repRed;
        repRed.reserve(static_cast<size_t>(estUnique + 16));
        std::vector<std::vector<int32_t>> groups;
        groups.reserve(static_cast<size_t>(estUnique + 16));

        int32_t i = 0;
        while (i < nRed) {
            int32_t j = i + 1;
            int32_t u0 = order[i];
            int64_t d0 = rPtr[u0 + 1] - rPtr[u0];
            while (j < nRed) {
                int32_t uj = order[j];
                if ((rPtr[uj + 1] - rPtr[uj]) != d0 || h1[uj] != h1[u0] || h2[uj] != h2[u0]) break;
                ++j;
            }
            int32_t firstGrp = static_cast<int32_t>(groups.size());
            for (int32_t k = i; k < j; ++k) {
                int32_t uk = order[k];
                int32_t matchedGrp = -1;
                for (int32_t g = firstGrp; g < static_cast<int32_t>(groups.size()); ++g) {
                    if (closedNbrEqual(uk, repRed[g])) {
                        matchedGrp = g;
                        break;
                    }
                }
                if (matchedGrp >= 0) {
                    redToCore[uk] = matchedGrp;
                    groups[matchedGrp].push_back(uk);
                } else {
                    int32_t newG = static_cast<int32_t>(groups.size());
                    redToCore[uk] = newG;
                    repRed.push_back(uk);
                    groups.push_back({uk});
                }
            }
            i = j;
        }

        const int32_t nC = static_cast<int32_t>(groups.size());
        out.core.n = nC;
        out.core.vwgt.resize(static_cast<size_t>(nC));
        out.core.totalWeight = 0;
        out.coreMemberPtr.resize(static_cast<size_t>(nC + 1), 0);
        out.coreMemberIds.reserve(static_cast<size_t>(nRed));

        for (int32_t c = 0; c < nC; ++c) {
            int32_t w = 0;
            for (int32_t ru : groups[c]) {
                int32_t mId = redToM[ru];
                out.coreMemberIds.push_back(mId);
                w += mWeight[mId];
            }
            out.coreMemberPtr[c + 1] = static_cast<int32_t>(out.coreMemberIds.size());
            out.core.vwgt[c] = w;
            out.core.totalWeight += w;
        }

        out.core.ptr.resize(static_cast<size_t>(nC + 1), 0);
        std::vector<int32_t> stamp(static_cast<size_t>(nC), -1);
        std::vector<int32_t> nbrBuf;
        nbrBuf.reserve(256);
        out.core.adj.reserve(static_cast<size_t>(rAdj.size() / 2 + 64));
        out.core.ewgt.reserve(static_cast<size_t>(rAdj.size() / 2 + 64));

        for (int32_t c = 0; c < nC; ++c) {
            int32_t rep = repRed[c];
            int32_t wc = out.core.vwgt[c];
            nbrBuf.clear();
            for (int64_t p = rPtr[rep]; p < rPtr[rep + 1]; ++p) {
                int32_t nc = redToCore[rAdj[p]];
                if (nc != c && stamp[nc] != c) {
                    stamp[nc] = c;
                    nbrBuf.push_back(nc);
                }
            }
            std::sort(nbrBuf.begin(), nbrBuf.end());
            for (int32_t nc : nbrBuf) {
                out.core.adj.push_back(nc);
                int64_t ew = static_cast<int64_t>(wc) * static_cast<int64_t>(out.core.vwgt[nc]);
                out.core.ewgt.push_back(static_cast<int32_t>(std::min<int64_t>(ew, 1000000)));
            }
            out.core.ptr[c + 1] = static_cast<int64_t>(out.core.adj.size());
        }
    } else {
        out.core.n = nRed;
        out.core.ptr = std::move(rPtr);
        out.core.adj = std::move(rAdj);
        out.core.vwgt.resize(static_cast<size_t>(nRed));
        out.core.totalWeight = 0;
        out.coreMemberPtr.resize(static_cast<size_t>(nRed + 1));
        out.coreMemberIds.resize(static_cast<size_t>(nRed));
        for (int32_t ru = 0; ru < nRed; ++ru) {
            int32_t mId = redToM[ru];
            out.core.vwgt[ru] = mWeight[mId];
            out.core.totalWeight += mWeight[mId];
            out.coreMemberPtr[ru] = ru;
            out.coreMemberIds[ru] = mId;
        }
        out.coreMemberPtr[nRed] = nRed;
        out.core.ewgt.assign(out.core.adj.size(), 1);
    }

    return out;
}

}  // namespace ncs_ext_smo

#endif  // NCS_EXT_SMO_PREPROCESS_HPP
