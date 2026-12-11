#ifndef NCS_EXT_SMO_ORDERING_HPP
#define NCS_EXT_SMO_ORDERING_HPP

#include "smo_types.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace ncs_ext_smo {

namespace detail {

// Indexed binary max-heap over vertex ids [0, n), keyed by int64_t gain (deterministic tie-break by smaller id).
struct IndexedMaxHeap {
    std::vector<int32_t> heap;  // 1-based
    std::vector<int32_t> pos;   // 0 if not in heap
    std::vector<int64_t> key;

    explicit IndexedMaxHeap(int32_t n) : pos(static_cast<size_t>(n), 0), key(static_cast<size_t>(n), 0) {
        heap.reserve(256);
        heap.push_back(-1);
    }

    inline bool Empty() const { return heap.size() <= 1; }
    inline bool Contains(int32_t v) const { return pos[v] != 0; }
    inline int32_t TopVertex() const { return heap[1]; }
    inline int64_t TopKey() const { return key[heap[1]]; }

    inline bool Better(int32_t a, int32_t b) const {
        return (key[a] != key[b]) ? (key[a] > key[b]) : (a < b);
    }

    inline void Clear() {
        for (size_t i = 1; i < heap.size(); ++i) pos[heap[i]] = 0;
        heap.resize(1);
    }

    inline void SiftUp(int32_t k) {
        int32_t v = heap[k];
        while (k > 1) {
            int32_t p = k >> 1;
            if (!Better(v, heap[p])) break;
            heap[k] = heap[p];
            pos[heap[k]] = k;
            k = p;
        }
        heap[k] = v;
        pos[v] = k;
    }

    inline void SiftDown(int32_t k) {
        int32_t sz = static_cast<int32_t>(heap.size()) - 1;
        int32_t v = heap[k];
        for (;;) {
            int32_t c = k << 1;
            if (c > sz) break;
            if (c < sz && Better(heap[c + 1], heap[c])) ++c;
            if (!Better(heap[c], v)) break;
            heap[k] = heap[c];
            pos[heap[k]] = k;
            k = c;
        }
        heap[k] = v;
        pos[v] = k;
    }

    inline void PushOrUpdate(int32_t v, int64_t kVal) {
        int32_t p = pos[v];
        key[v] = kVal;
        if (p == 0) {
            int32_t k = static_cast<int32_t>(heap.size());
            heap.push_back(v);
            pos[v] = k;
            SiftUp(k);
        } else {
            SiftUp(p);
            SiftDown(pos[v]);
        }
    }

    inline void Remove(int32_t v) {
        int32_t p = pos[v];
        if (p == 0) return;
        pos[v] = 0;
        int32_t last = heap.back();
        heap.pop_back();
        if (p < static_cast<int32_t>(heap.size())) {
            heap[p] = last;
            pos[last] = p;
            SiftUp(p);
            SiftDown(pos[last]);
        }
    }

    inline int32_t PopMax() {
        int32_t res = heap[1];
        Remove(res);
        return res;
    }
};

// Dinic Max-Flow for exact minimum-weight bipartite vertex cover & 3-layer wide-band separator refinement.
struct DinicFlow {
    struct Edge {
        int32_t to;
        int32_t rev;
        int64_t cap;
    };

    int32_t n = 0;
    std::vector<std::vector<Edge>> adj;
    std::vector<int32_t> level;
    std::vector<int32_t> iter;
    std::vector<int32_t> bfsQ;

    explicit DinicFlow(int32_t nodes)
        : n(nodes), adj(static_cast<size_t>(nodes)), level(static_cast<size_t>(nodes)),
          iter(static_cast<size_t>(nodes)) {
        bfsQ.reserve(static_cast<size_t>(nodes));
    }

    inline void AddEdge(int32_t u, int32_t v, int64_t cap) {
        Edge a{v, static_cast<int32_t>(adj[v].size()), cap};
        Edge b{u, static_cast<int32_t>(adj[u].size()), 0};
        adj[u].push_back(a);
        adj[v].push_back(b);
    }

    bool Bfs(int32_t s, int32_t t) {
        std::fill(level.begin(), level.end(), -1);
        bfsQ.clear();
        level[s] = 0;
        bfsQ.push_back(s);
        for (size_t qh = 0; qh < bfsQ.size(); ++qh) {
            int32_t u = bfsQ[qh];
            for (const Edge& e : adj[u]) {
                if (e.cap > 0 && level[e.to] < 0) {
                    level[e.to] = level[u] + 1;
                    bfsQ.push_back(e.to);
                    if (e.to == t) return true;
                }
            }
        }
        return level[t] >= 0;
    }

    int64_t Dfs(int32_t u, int32_t t, int64_t pushed) {
        if (pushed == 0 || u == t) return pushed;
        for (int32_t& cid = iter[u]; cid < static_cast<int32_t>(adj[u].size()); ++cid) {
            Edge& e = adj[u][cid];
            if (e.cap > 0 && level[e.to] == level[u] + 1) {
                int64_t tr = Dfs(e.to, t, std::min<int64_t>(pushed, e.cap));
                if (tr > 0) {
                    e.cap -= tr;
                    adj[e.to][e.rev].cap += tr;
                    return tr;
                }
            }
        }
        return 0;
    }

    int64_t MaxFlow(int32_t s, int32_t t) {
        int64_t flow = 0;
        const int64_t INF_PUSH = std::numeric_limits<int64_t>::max() / 4;
        while (Bfs(s, t)) {
            std::fill(iter.begin(), iter.end(), 0);
            while (int64_t pushed = Dfs(s, t, INF_PUSH)) {
                flow += pushed;
            }
        }
        return flow;
    }

    void ComputeReachable(int32_t s, std::vector<uint8_t>& reach) {
        reach.assign(static_cast<size_t>(n), 0);
        bfsQ.clear();
        reach[s] = 1;
        bfsQ.push_back(s);
        for (size_t qh = 0; qh < bfsQ.size(); ++qh) {
            int32_t u = bfsQ[qh];
            for (const Edge& e : adj[u]) {
                if (e.cap > 0 && !reach[e.to]) {
                    reach[e.to] = 1;
                    bfsQ.push_back(e.to);
                }
            }
        }
    }
};

// Convert edge bisection side[v] in {0, 1} into EXACT minimum-weight vertex separator part[v] in {0, 1, 2}.
inline void BipartiteMinVertexCover(const WeightedGraph& g, const std::vector<uint8_t>& side,
                                    std::vector<uint8_t>& part, int64_t& wA, int64_t& wB, int64_t& wS) {
    const int32_t n = g.n;
    part.resize(static_cast<size_t>(n));
    std::vector<int32_t> bdId(static_cast<size_t>(n), -1);
    std::vector<int32_t> bdVertsA, bdVertsB;
    bdVertsA.reserve(static_cast<size_t>(n / 4 + 16));
    bdVertsB.reserve(static_cast<size_t>(n / 4 + 16));

    for (int32_t u = 0; u < n; ++u) {
        part[u] = side[u];
        bool touchesOther = false;
        uint8_t su = side[u];
        for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
            if (side[g.adj[p]] != su) {
                touchesOther = true;
                break;
            }
        }
        if (touchesOther) {
            if (su == 0) {
                bdId[u] = static_cast<int32_t>(bdVertsA.size());
                bdVertsA.push_back(u);
            } else {
                bdId[u] = static_cast<int32_t>(bdVertsB.size());
                bdVertsB.push_back(u);
            }
        }
    }

    const int32_t nA = static_cast<int32_t>(bdVertsA.size());
    const int32_t nB = static_cast<int32_t>(bdVertsB.size());
    if (nA > 0 && nB > 0) {
        const int32_t SRC = nA + nB;
        const int32_t SNK = SRC + 1;
        const int64_t INF_CAP = g.totalWeight + 1;
        DinicFlow dinic(SNK + 1);
        for (int32_t i = 0; i < nA; ++i) {
            dinic.AddEdge(SRC, i, static_cast<int64_t>(g.vwgt[bdVertsA[i]]));
        }
        for (int32_t j = 0; j < nB; ++j) {
            dinic.AddEdge(nA + j, SNK, static_cast<int64_t>(g.vwgt[bdVertsB[j]]));
        }
        for (int32_t i = 0; i < nA; ++i) {
            int32_t u = bdVertsA[i];
            for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                int32_t v = g.adj[p];
                if (side[v] == 1 && bdId[v] >= 0) {
                    dinic.AddEdge(i, nA + bdId[v], INF_CAP);
                }
            }
        }
        dinic.MaxFlow(SRC, SNK);
        std::vector<uint8_t> reach;
        dinic.ComputeReachable(SRC, reach);
        for (int32_t i = 0; i < nA; ++i) {
            if (!reach[i]) part[bdVertsA[i]] = 2;
        }
        for (int32_t j = 0; j < nB; ++j) {
            if (reach[nA + j]) part[bdVertsB[j]] = 2;
        }
    }

    wA = wB = wS = 0;
    for (int32_t u = 0; u < n; ++u) {
        if (part[u] == 0) wA += g.vwgt[u];
        else if (part[u] == 1) wB += g.vwgt[u];
        else wS += g.vwgt[u];
    }
}

// Weighted 1-Sided Vertex-Separator FM Refinement (METIS FM_2WayNodeRefine1Sided).
// Sweeps the entire separator sheet smoothly in ONE direction (S -> targetSide), flattening 3D staircases!
inline void RefineVertexSeparator1Sided(const WeightedGraph& g, std::vector<uint8_t>& part,
                                        int64_t& wA, int64_t& wB, int64_t& wS,
                                        double maxImbal, int32_t nSweeps) {
    const int32_t n = g.n;
    if (n <= 2 || wS <= 0 || wA <= 0 || wB <= 0) return;

    int32_t maxVwgt = 1;
    for (int32_t u = 0; u < n; ++u) {
        if (g.vwgt[u] > maxVwgt) maxVwgt = g.vwgt[u];
    }

    std::vector<int64_t> edOther(static_cast<size_t>(n), 0);
    std::vector<int32_t> sepList;
    sepList.reserve(static_cast<size_t>(n / 8 + 64));

    IndexedMaxHeap pq(n);
    std::vector<int32_t> lockedStamp(static_cast<size_t>(n), 0);
    std::vector<int32_t> addedStamp(static_cast<size_t>(n), 0);
    int32_t passStamp = 0;
    int32_t addStamp = 0;

    struct UndoEntry {
        int32_t v;
        uint8_t oldPart;
    };
    std::vector<UndoEntry> undoLog;
    std::vector<int32_t> added;
    added.reserve(64);

    // Alternate starting with the lighter side (to improve balance while shrinking S!)
    int32_t firstDir = (wA <= wB) ? 0 : 1;

    for (int32_t sw = 0; sw < nSweeps; ++sw) {
        const uint8_t targetSide = static_cast<uint8_t>((firstDir + sw) & 1);
        const uint8_t otherSide = static_cast<uint8_t>(1 - targetSide);

        sepList.clear();
        wA = wB = wS = 0;
        for (int32_t u = 0; u < n; ++u) {
            if (part[u] == 0) wA += g.vwgt[u];
            else if (part[u] == 1) wB += g.vwgt[u];
            else {
                wS += g.vwgt[u];
                sepList.push_back(u);
                int64_t eo = 0;
                for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                    int32_t v = g.adj[p];
                    if (part[v] == otherSide) eo += g.vwgt[v];
                }
                edOther[u] = eo;
            }
        }
        if (sepList.empty()) break;

        ++passStamp;
        pq.Clear();
        undoLog.clear();
        for (int32_t u : sepList) {
            pq.PushOrUpdate(u, static_cast<int64_t>(g.vwgt[u]) - edOther[u]);
        }

        const int64_t initWS = wS;
        int64_t bestWS = wS;
        int64_t bestDiff = std::llabs(wA - wB);
        int64_t initLim = static_cast<int64_t>(maxImbal * static_cast<double>(wA + wB)) + maxVwgt;
        bool bestBal = (wA > 0 && wB > 0 && std::max(wA, wB) <= initLim);
        size_t bestLogPos = 0;

        const double avgDeg = static_cast<double>(g.NumDirectedEdges()) / std::max<int32_t>(1, n);
        const int32_t negCap = (avgDeg > 120.0) ? 400 : 4000;
        const int32_t maxNegMoves = std::clamp<int32_t>(static_cast<int32_t>(sepList.size() / 2), 80, negCap);
        int32_t negMoves = 0;

        while (!pq.Empty()) {
            int64_t topGain = pq.TopKey();
            int32_t u = pq.PopMax();
            if (part[u] != 2 || lockedStamp[u] == passStamp) continue;
            lockedStamp[u] = passStamp;

            int64_t wu = g.vwgt[u];
            int64_t pullW = edOther[u];
            int64_t nextTargetW = ((targetSide == 0) ? wA : wB) + wu;
            int64_t nextOtherW = ((otherSide == 0) ? wA : wB) - pullW;
            if (nextOtherW <= 0) continue;

            // Enforce soft balance limit unless we are currently moving into the smaller side
            int64_t nextLim = static_cast<int64_t>(maxImbal * static_cast<double>(nextTargetW + nextOtherW)) + maxVwgt;
            if (nextTargetW > nextLim && nextTargetW > nextOtherW) {
                if (topGain < 0) break;  // Stop pushing further into overloaded side once gain turns negative
                continue;
            }

            added.clear();
            ++addStamp;
            for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                int32_t v = g.adj[p];
                if (part[v] == otherSide) {
                    added.push_back(v);
                    addedStamp[v] = addStamp;
                }
            }

            undoLog.push_back({u, 2});
            part[u] = targetSide;
            wS -= wu;
            if (targetSide == 0) wA += wu;
            else wB += wu;

            for (int32_t v : added) {
                int64_t wv = g.vwgt[v];
                undoLog.push_back({v, otherSide});
                part[v] = 2;
                wS += wv;
                if (otherSide == 0) wA -= wv;
                else wB -= wv;
            }

            for (int32_t v : added) {
                int64_t wv = g.vwgt[v];
                int64_t eo = 0;
                for (int64_t p = g.ptr[v]; p < g.ptr[v + 1]; ++p) {
                    int32_t z = g.adj[p];
                    if (part[z] == otherSide) {
                        eo += g.vwgt[z];
                    } else if (part[z] == 2 && addedStamp[z] != addStamp) {
                        edOther[z] -= wv;
                        if (lockedStamp[z] != passStamp) {
                            pq.PushOrUpdate(z, static_cast<int64_t>(g.vwgt[z]) - edOther[z]);
                        }
                    }
                }
                edOther[v] = eo;
                if (lockedStamp[v] != passStamp) {
                    pq.PushOrUpdate(v, wv - eo);
                }
            }

            int64_t curDiff = std::llabs(wA - wB);
            int64_t curLim = static_cast<int64_t>(maxImbal * static_cast<double>(wA + wB)) + maxVwgt;
            bool curBal = (wA > 0 && wB > 0 && std::max(wA, wB) <= curLim);

            bool improved = false;
            if (curBal) {
                if (!bestBal || wS < bestWS || (wS == bestWS && curDiff < bestDiff)) improved = true;
            } else if (!bestBal && wA > 0 && wB > 0) {
                if (curDiff < bestDiff || (curDiff == bestDiff && wS < bestWS)) improved = true;
            }

            if (improved) {
                bestBal = curBal;
                bestWS = wS;
                bestDiff = curDiff;
                bestLogPos = undoLog.size();
                negMoves = 0;
            } else if (topGain < 0) {
                ++negMoves;
                if (negMoves >= maxNegMoves) break;
            }
        }

        for (size_t k = undoLog.size(); k > bestLogPos; --k) {
            part[undoLog[k - 1].v] = undoLog[k - 1].oldPart;
        }
        wA = wB = wS = 0;
        for (int32_t u = 0; u < n; ++u) {
            if (part[u] == 0) wA += g.vwgt[u];
            else if (part[u] == 1) wB += g.vwgt[u];
            else wS += g.vwgt[u];
        }
        if (sw >= 1 && bestWS >= initWS) break;
    }
}

// Weighted 2-Sided Vertex-Separator Fiduccia-Mattheyses (FM) Refinement.
inline void RefineVertexSeparatorFM(const WeightedGraph& g, std::vector<uint8_t>& part,
                                    int64_t& wA, int64_t& wB, int64_t& wS,
                                    double maxImbal, int32_t maxPasses) {
    const int32_t n = g.n;
    if (n <= 2 || wS == 0) return;

    std::vector<int64_t> edA(static_cast<size_t>(n), 0);
    std::vector<int64_t> edB(static_cast<size_t>(n), 0);
    std::vector<int32_t> sepList;
    sepList.reserve(static_cast<size_t>(n / 8 + 64));

    auto initSepDegrees = [&]() {
        sepList.clear();
        wA = wB = wS = 0;
        for (int32_t u = 0; u < n; ++u) {
            if (part[u] == 0) wA += g.vwgt[u];
            else if (part[u] == 1) wB += g.vwgt[u];
            else {
                wS += g.vwgt[u];
                sepList.push_back(u);
                int64_t ea = 0, eb = 0;
                for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                    int32_t v = g.adj[p];
                    if (part[v] == 0) ea += g.vwgt[v];
                    else if (part[v] == 1) eb += g.vwgt[v];
                }
                edA[u] = ea;
                edB[u] = eb;
            }
        }
    };

    // Free zero-cost cleanup: any u in S with no neighbor in B moves to A (and vice versa).
    initSepDegrees();
    bool cleaned = true;
    while (cleaned) {
        cleaned = false;
        for (int32_t u : sepList) {
            if (part[u] != 2) continue;
            if (edB[u] == 0 && (edA[u] > 0 || wA <= wB)) {
                part[u] = 0;
                wS -= g.vwgt[u];
                wA += g.vwgt[u];
                for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                    int32_t v = g.adj[p];
                    if (part[v] == 2) edA[v] += g.vwgt[u];
                }
                cleaned = true;
            } else if (edA[u] == 0) {
                part[u] = 1;
                wS -= g.vwgt[u];
                wB += g.vwgt[u];
                for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                    int32_t v = g.adj[p];
                    if (part[v] == 2) edB[v] += g.vwgt[u];
                }
                cleaned = true;
            }
        }
    }

    int32_t maxVwgt = 1;
    for (int32_t u = 0; u < n; ++u) {
        if (g.vwgt[u] > maxVwgt) maxVwgt = g.vwgt[u];
    }

    IndexedMaxHeap heapA(n), heapB(n);
    std::vector<int32_t> lockedStamp(static_cast<size_t>(n), 0);
    std::vector<int32_t> addedStamp(static_cast<size_t>(n), 0);
    int32_t passStamp = 0;
    int32_t addStamp = 0;

    struct UndoEntry {
        int32_t v;
        uint8_t oldPart;
    };
    std::vector<UndoEntry> undoLog;
    std::vector<int32_t> added;
    added.reserve(64);

    for (int32_t pass = 0; pass < maxPasses; ++pass) {
        initSepDegrees();
        if (sepList.empty()) break;

        ++passStamp;
        heapA.Clear();
        heapB.Clear();
        undoLog.clear();

        for (int32_t u : sepList) {
            heapA.PushOrUpdate(u, static_cast<int64_t>(g.vwgt[u]) - edB[u]);
            heapB.PushOrUpdate(u, static_cast<int64_t>(g.vwgt[u]) - edA[u]);
        }

        const int64_t initWS = wS;
        const int64_t initDiff = std::llabs(wA - wB);
        int64_t bestWS = wS;
        int64_t bestDiff = initDiff;
        bool bestBalanced = (wA > 0 && wB > 0 &&
                             std::max(wA, wB) <= static_cast<int64_t>(maxImbal * static_cast<double>(wA + wB)) + maxVwgt);
        size_t bestLogPos = 0;

        // Generous negative-gain hill-climbing limit scaled to separator size (capped on dense graphs)
        const double avgDeg = static_cast<double>(g.NumDirectedEdges()) / std::max<int32_t>(1, n);
        const int32_t negCap = (avgDeg > 120.0) ? 450 : 4500;
        const int32_t maxNegMoves = std::clamp<int32_t>(static_cast<int32_t>(sepList.size() / 2), 80, negCap);
        int32_t negMoves = 0;
        int32_t zeroMoves = 0;

        while (!heapA.Empty() || !heapB.Empty()) {
            int64_t lim = static_cast<int64_t>(maxImbal * static_cast<double>(wA + wB)) + maxVwgt;
            bool canA = !heapA.Empty();
            bool canB = !heapB.Empty();
            int32_t target = -1;

            if (canA && canB) {
                bool aOver = (wA > lim);
                bool bOver = (wB > lim);
                if (aOver && !bOver) {
                    target = 1;
                } else if (bOver && !aOver) {
                    target = 0;
                } else {
                    int64_t gA = heapA.TopKey();
                    int64_t gB = heapB.TopKey();
                    if (gA > gB) target = 0;
                    else if (gB > gA) target = 1;
                    else target = (wA <= wB) ? 0 : 1;
                }
            } else if (canA) {
                target = 0;
            } else {
                target = 1;
            }

            int64_t moveGain = (target == 0) ? heapA.TopKey() : heapB.TopKey();
            int32_t u = (target == 0) ? heapA.PopMax() : heapB.PopMax();
            if (target == 0) heapB.Remove(u);
            else heapA.Remove(u);

            if (part[u] != 2 || lockedStamp[u] == passStamp) continue;
            lockedStamp[u] = passStamp;

            const uint8_t targetSide = static_cast<uint8_t>(target);
            const uint8_t otherSide = static_cast<uint8_t>(1 - target);
            const int64_t wu = g.vwgt[u];

            int64_t pullOtherW = (target == 0) ? edB[u] : edA[u];
            if ((target == 0 && wB - pullOtherW <= 0) || (target == 1 && wA - pullOtherW <= 0)) {
                continue;
            }

            added.clear();
            ++addStamp;
            for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                int32_t v = g.adj[p];
                if (part[v] == otherSide) {
                    added.push_back(v);
                    addedStamp[v] = addStamp;
                }
            }

            undoLog.push_back({u, 2});
            part[u] = targetSide;
            wS -= wu;
            if (targetSide == 0) wA += wu;
            else wB += wu;

            for (int32_t v : added) {
                int64_t wv = g.vwgt[v];
                undoLog.push_back({v, otherSide});
                part[v] = 2;
                wS += wv;
                if (otherSide == 0) wA -= wv;
                else wB -= wv;
            }

            for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                int32_t v = g.adj[p];
                if (part[v] == 2 && addedStamp[v] != addStamp) {
                    if (targetSide == 0) {
                        edA[v] += wu;
                        if (lockedStamp[v] != passStamp) {
                            heapB.PushOrUpdate(v, static_cast<int64_t>(g.vwgt[v]) - edA[v]);
                        }
                    } else {
                        edB[v] += wu;
                        if (lockedStamp[v] != passStamp) {
                            heapA.PushOrUpdate(v, static_cast<int64_t>(g.vwgt[v]) - edB[v]);
                        }
                    }
                }
            }

            for (int32_t v : added) {
                int64_t wv = g.vwgt[v];
                int64_t ea = 0, eb = 0;
                for (int64_t p = g.ptr[v]; p < g.ptr[v + 1]; ++p) {
                    int32_t z = g.adj[p];
                    if (part[z] == 0) {
                        ea += g.vwgt[z];
                    } else if (part[z] == 1) {
                        eb += g.vwgt[z];
                    } else if (addedStamp[z] != addStamp) {
                        if (otherSide == 0) {
                            edA[z] -= wv;
                            if (lockedStamp[z] != passStamp) {
                                heapB.PushOrUpdate(z, static_cast<int64_t>(g.vwgt[z]) - edA[z]);
                            }
                        } else {
                            edB[z] -= wv;
                            if (lockedStamp[z] != passStamp) {
                                heapA.PushOrUpdate(z, static_cast<int64_t>(g.vwgt[z]) - edB[z]);
                            }
                        }
                    }
                }
                edA[v] = ea;
                edB[v] = eb;
                if (lockedStamp[v] != passStamp) {
                    heapA.PushOrUpdate(v, wv - eb);
                    heapB.PushOrUpdate(v, wv - ea);
                }
            }

            int64_t curDiff = std::llabs(wA - wB);
            int64_t curLim = static_cast<int64_t>(maxImbal * static_cast<double>(wA + wB)) + maxVwgt;
            bool curBal = (wA > 0 && wB > 0 && std::max(wA, wB) <= curLim);

            bool improved = false;
            if (curBal) {
                if (!bestBalanced) {
                    improved = true;
                } else if (wS < bestWS || (wS == bestWS && curDiff < bestDiff)) {
                    improved = true;
                }
            } else if (!bestBalanced && wA > 0 && wB > 0) {
                if (curDiff < bestDiff || (curDiff == bestDiff && wS < bestWS)) {
                    improved = true;
                }
            }

            if (improved) {
                bestBalanced = curBal;
                bestWS = wS;
                bestDiff = curDiff;
                bestLogPos = undoLog.size();
                negMoves = 0;
                zeroMoves = 0;
            } else if (moveGain < 0) {
                ++negMoves;
                if (negMoves >= maxNegMoves) break;
            } else if (moveGain == 0) {
                ++zeroMoves;
                if (zeroMoves >= maxNegMoves * 2) break;
            }
        }

        for (size_t k = undoLog.size(); k > bestLogPos; --k) {
            part[undoLog[k - 1].v] = undoLog[k - 1].oldPart;
        }
        wA = wB = wS = 0;
        for (int32_t u = 0; u < n; ++u) {
            if (part[u] == 0) wA += g.vwgt[u];
            else if (part[u] == 1) wB += g.vwgt[u];
            else wS += g.vwgt[u];
        }
        if (bestWS >= initWS && bestDiff >= initDiff) break;
    }
}

// Ashcraft-Liu 3-layer Wide-Band Exact Min-Vertex-Cut Global Separator Refinement.
inline void RefineSeparatorWideFlow(const WeightedGraph& g, std::vector<uint8_t>& part,
                                    int64_t& wA, int64_t& wB, int64_t& wS,
                                    double maxImbal, int32_t maxBandSize = 10000,
                                    int64_t maxBandEdges = 80000) {
    const int32_t n = g.n;
    if (wS <= 0 || wA <= 0 || wB <= 0) return;

    std::vector<int32_t> bandMap(static_cast<size_t>(n), -1);
    std::vector<int32_t> bandVerts;
    bandVerts.reserve(4096);

    for (int32_t u = 0; u < n; ++u) {
        if (part[u] == 2) {
            bandMap[u] = static_cast<int32_t>(bandVerts.size());
            bandVerts.push_back(u);
        }
    }
    const int32_t origSepCnt = static_cast<int32_t>(bandVerts.size());
    const int32_t effBandCap = std::min<int32_t>(maxBandSize, origSepCnt * 6 + 64);
    if (origSepCnt < 4 || origSepCnt > maxBandSize / 2) return;

    int64_t estEdges = 0;
    for (int32_t i = 0; i < origSepCnt; ++i) {
        int32_t u = bandVerts[i];
        estEdges += (g.ptr[u + 1] - g.ptr[u]);
        if (estEdges > maxBandEdges) return;
        for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
            int32_t v = g.adj[p];
            if (bandMap[v] == -1) {
                bandMap[v] = static_cast<int32_t>(bandVerts.size());
                bandVerts.push_back(v);
                estEdges += (g.ptr[v + 1] - g.ptr[v]);
                if (static_cast<int32_t>(bandVerts.size()) > effBandCap || estEdges > maxBandEdges) return;
            }
        }
    }

    const int32_t B = static_cast<int32_t>(bandVerts.size());
    const int32_t SRC = 2 * B;
    const int32_t SNK = SRC + 1;
    const int64_t INF_CAP = g.totalWeight + 1;
    DinicFlow dinic(SNK + 1);

    int32_t cntTouchA = 0, cntTouchB = 0;
    for (int32_t i = 0; i < B; ++i) {
        int32_t u = bandVerts[i];
        dinic.AddEdge(2 * i, 2 * i + 1, static_cast<int64_t>(g.vwgt[u]));
        bool touchOutA = false;
        bool touchOutB = false;
        for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
            int32_t v = g.adj[p];
            int32_t mv = bandMap[v];
            if (mv >= 0) {
                dinic.AddEdge(2 * i + 1, 2 * mv, INF_CAP);
            } else {
                if (part[v] == 0) touchOutA = true;
                else if (part[v] == 1) touchOutB = true;
            }
        }
        if (touchOutA) {
            dinic.AddEdge(SRC, 2 * i, INF_CAP);
            ++cntTouchA;
        }
        if (touchOutB) {
            dinic.AddEdge(2 * i + 1, SNK, INF_CAP);
            ++cntTouchB;
        }
    }
    if (cntTouchA == 0 || cntTouchB == 0) return;

    int64_t newWS = dinic.MaxFlow(SRC, SNK);
    if (newWS >= wS) return;

    std::vector<uint8_t> reach;
    dinic.ComputeReachable(SRC, reach);

    int64_t nA = wA, nB = wB, nS = wS;
    for (int32_t i = 0; i < B; ++i) {
        int32_t u = bandVerts[i];
        int64_t wu = g.vwgt[u];
        if (part[u] == 0) nA -= wu;
        else if (part[u] == 1) nB -= wu;
        else nS -= wu;

        bool rIn = (reach[2 * i] != 0);
        bool rOut = (reach[2 * i + 1] != 0);
        if (rIn && !rOut) nS += wu;
        else if (rIn && rOut) nA += wu;
        else nB += wu;
    }

    if (nA <= 0 || nB <= 0) return;
    if (std::max(nA, nB) > static_cast<int64_t>((maxImbal + 0.03) * static_cast<double>(nA + nB))) return;

    for (int32_t i = 0; i < B; ++i) {
        int32_t u = bandVerts[i];
        bool rIn = (reach[2 * i] != 0);
        bool rOut = (reach[2 * i + 1] != 0);
        if (rIn && !rOut) part[u] = 2;
        else if (rIn && rOut) part[u] = 0;
        else part[u] = 1;
    }
    wA = nA;
    wB = nB;
    wS = nS;
}

// Heavy-Edge Coarsening (SHEM + guarded 2-hop fallback) with optional partition constraint for V-Cycles.
inline WeightedGraph CoarsenGraph(const WeightedGraph& g, uint64_t seed,
                                  std::vector<int32_t>& fineToCoarse,
                                  const std::vector<uint8_t>* partConstraint = nullptr) {
    const int32_t n = g.n;
    fineToCoarse.assign(static_cast<size_t>(n), -1);

    std::vector<int32_t> visitOrder(static_cast<size_t>(n));
    std::iota(visitOrder.begin(), visitOrder.end(), 0);
    int32_t buckets[32] = {0};
    auto degBucket = [&](int32_t u) -> int32_t {
        uint32_t d = static_cast<uint32_t>(g.ptr[u + 1] - g.ptr[u]);
        int32_t b = 0;
        while (d > 0 && b < 31) { d >>= 1; ++b; }
        return b;
    };
    for (int32_t u = 0; u < n; ++u) buckets[degBucket(u)]++;
    int32_t bStart[33];
    bStart[0] = 0;
    for (int32_t b = 0; b < 32; ++b) bStart[b + 1] = bStart[b] + buckets[b];
    int32_t bCur[32];
    for (int32_t b = 0; b < 32; ++b) bCur[b] = bStart[b];
    for (int32_t u = 0; u < n; ++u) visitOrder[bCur[degBucket(u)]++] = u;

    SplitMix64 rng(seed);
    for (int32_t b = 0; b < 32; ++b) {
        int32_t lo = bStart[b], hi = bStart[b + 1];
        for (int32_t i = hi - 1; i > lo; --i) {
            int32_t j = lo + static_cast<int32_t>(rng.Bounded(static_cast<uint32_t>(i - lo + 1)));
            std::swap(visitOrder[i], visitOrder[j]);
        }
    }

    const int64_t maxW = std::max<int64_t>(2, g.totalWeight / 80);
    std::vector<int32_t> match(static_cast<size_t>(n), -1);
    int32_t matchedCnt = 0;

    // Pass 1: 1-hop Sorted Heavy-Edge Matching normalized by combined vertex weight
    for (int32_t idx = 0; idx < n; ++idx) {
        int32_t u = visitOrder[idx];
        if (match[u] != -1) continue;
        int32_t bestV = -1;
        double bestScore = -1.0;
        int64_t wu = g.vwgt[u];
        uint8_t pu = partConstraint ? (*partConstraint)[u] : 0;
        for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
            int32_t v = g.adj[p];
            if (match[v] != -1) continue;
            if (partConstraint && (*partConstraint)[v] != pu) continue;
            int64_t combW = wu + g.vwgt[v];
            if (combW > maxW) continue;
            double sc = static_cast<double>(g.ewgt[p]) / static_cast<double>(combW);
            if (sc > bestScore) {
                bestScore = sc;
                bestV = v;
            }
        }
        if (bestV != -1) {
            match[u] = bestV;
            match[bestV] = u;
            matchedCnt += 2;
        }
    }

    // Pass 2: 2-hop matching fallback ONLY on sparse irregular unconstrained graphs
    const double avgDeg = static_cast<double>(g.NumDirectedEdges()) / std::max<int32_t>(1, n);
    if (!partConstraint && matchedCnt < n / 2 && avgDeg < 64.0) {
        for (int32_t idx = n - 1; idx >= 0; --idx) {
            int32_t z = visitOrder[idx];
            int32_t prevUnmatched = -1;
            for (int64_t p = g.ptr[z]; p < g.ptr[z + 1]; ++p) {
                int32_t u = g.adj[p];
                if (match[u] != -1) continue;
                if (prevUnmatched == -1) {
                    prevUnmatched = u;
                } else {
                    if (static_cast<int64_t>(g.vwgt[prevUnmatched]) + g.vwgt[u] <= maxW) {
                        match[prevUnmatched] = u;
                        match[u] = prevUnmatched;
                        matchedCnt += 2;
                        prevUnmatched = -1;
                    } else {
                        prevUnmatched = u;
                    }
                }
            }
        }
    }

    WeightedGraph cg;
    cg.totalWeight = g.totalWeight;
    std::vector<int32_t> cMem0, cMem1;
    cMem0.reserve(static_cast<size_t>(n));
    cMem1.reserve(static_cast<size_t>(n));
    for (int32_t u = 0; u < n; ++u) {
        if (fineToCoarse[u] != -1) continue;
        int32_t cid = static_cast<int32_t>(cMem0.size());
        int32_t v = match[u];
        if (v != -1 && fineToCoarse[v] == -1) {
            fineToCoarse[u] = cid;
            fineToCoarse[v] = cid;
            cMem0.push_back(u);
            cMem1.push_back(v);
            cg.vwgt.push_back(g.vwgt[u] + g.vwgt[v]);
        } else {
            fineToCoarse[u] = cid;
            cMem0.push_back(u);
            cMem1.push_back(-1);
            cg.vwgt.push_back(g.vwgt[u]);
        }
    }

    const int32_t cn = static_cast<int32_t>(cMem0.size());
    cg.n = cn;
    cg.ptr.resize(static_cast<size_t>(cn + 1), 0);
    cg.adj.reserve(g.adj.size());
    cg.ewgt.reserve(g.ewgt.size());

    std::vector<int32_t> seenStamp(static_cast<size_t>(cn), -1);
    std::vector<int32_t> seenPos(static_cast<size_t>(cn), -1);
    for (int32_t c = 0; c < cn; ++c) {
        int64_t rowStart = static_cast<int64_t>(cg.adj.size());
        auto addEdgesOf = [&](int32_t u) {
            for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                int32_t nc = fineToCoarse[g.adj[p]];
                if (nc == c) continue;
                if (seenStamp[nc] != c) {
                    seenStamp[nc] = c;
                    seenPos[nc] = static_cast<int32_t>(cg.adj.size() - static_cast<size_t>(rowStart));
                    cg.adj.push_back(nc);
                    cg.ewgt.push_back(g.ewgt[p]);
                } else {
                    int64_t idx = rowStart + seenPos[nc];
                    int64_t sumW = static_cast<int64_t>(cg.ewgt[idx]) + g.ewgt[p];
                    cg.ewgt[idx] = static_cast<int32_t>(std::min<int64_t>(sumW, 100000000));
                }
            }
        };
        addEdgesOf(cMem0[c]);
        if (cMem1[c] >= 0) addEdgesOf(cMem1[c]);
        cg.ptr[c + 1] = static_cast<int64_t>(cg.adj.size());
    }

    return cg;
}

// Direct Vertex-Separator Region Growing (METIS GrowBisectionNode):
// Works reliably EVEN on dense coarse graphs (Ga19As19H42, Si41Ge41H72, mouse_gene) where edge-cut min-cover collapses!
inline void GrowVertexSeparatorDirect(const WeightedGraph& g, int32_t seedV, double targetFrac,
                                      std::vector<uint8_t>& part, int64_t& wA, int64_t& wB, int64_t& wS) {
    const int32_t n = g.n;
    part.assign(static_cast<size_t>(n), 1);  // all in B initially
    wA = 0;
    wS = 0;
    wB = g.totalWeight;

    std::vector<int64_t> edB(static_cast<size_t>(n), 0);
    IndexedMaxHeap pq(n);
    std::vector<int32_t> added;
    added.reserve(64);
    std::vector<int32_t> addedStamp(static_cast<size_t>(n), 0);
    int32_t stamp = 0;

    auto moveToA = [&](int32_t u) {
        int64_t wu = g.vwgt[u];
        if (part[u] == 1) wB -= wu;
        else if (part[u] == 2) wS -= wu;
        part[u] = 0;
        wA += wu;

        added.clear();
        ++stamp;
        for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
            int32_t v = g.adj[p];
            if (part[v] == 1) {
                added.push_back(v);
                addedStamp[v] = stamp;
                part[v] = 2;
                wB -= g.vwgt[v];
                wS += g.vwgt[v];
            }
        }
        for (int32_t v : added) {
            int64_t wv = g.vwgt[v];
            int64_t eb = 0;
            for (int64_t p = g.ptr[v]; p < g.ptr[v + 1]; ++p) {
                int32_t z = g.adj[p];
                if (part[z] == 1) {
                    eb += g.vwgt[z];
                } else if (part[z] == 2 && addedStamp[z] != stamp) {
                    edB[z] -= wv;
                    pq.PushOrUpdate(z, static_cast<int64_t>(g.vwgt[z]) - edB[z]);
                }
            }
            edB[v] = eb;
            pq.PushOrUpdate(v, wv - eb);
        }
    };

    moveToA(seedV);
    const int64_t targetA = static_cast<int64_t>(targetFrac * static_cast<double>(g.totalWeight));
    const int64_t minKeepB = std::max<int64_t>(1, (g.totalWeight * 22) / 100);

    int64_t bestWS = std::numeric_limits<int64_t>::max();
    std::vector<uint8_t> bestSnap;
    int64_t bestA = 0, bestB = 0;

    int32_t nextScan = 0;
    while (wA < targetA && wB > minKeepB) {
        int32_t u = -1;
        if (!pq.Empty()) {
            u = pq.PopMax();
            if (part[u] != 2) continue;
            if (wB - edB[u] <= 0) break;
        } else {
            while (nextScan < n && part[nextScan] != 1) ++nextScan;
            if (nextScan >= n) break;
            u = nextScan;
            if (wA + g.vwgt[u] >= g.totalWeight) break;
        }
        moveToA(u);

        // Snapshot best balanced state along the growth trajectory
        if (wA > 0 && wB > 0 && std::max(wA, wB) <= static_cast<int64_t>(0.58 * static_cast<double>(wA + wB))) {
            if (wS < bestWS) {
                bestWS = wS;
                bestA = wA;
                bestB = wB;
                bestSnap = part;
            }
        }
    }

    if (!bestSnap.empty()) {
        part.swap(bestSnap);
        wA = bestA;
        wB = bestB;
        wS = bestWS;
    }
}

// Fast 2-way Edge-Cut FM refinement on coarse graphs before BipartiteMinVertexCover.
// Smooths greedy GGGP protrusions so Koenig/Dinic min-vertex-cover extracts thinner planar separators.
inline void RefineEdgeBisectionFM(const WeightedGraph& g, std::vector<uint8_t>& side,
                                  double maxImbal, int32_t maxPasses = 2) {
    const int32_t n = g.n;
    if (n <= 4) return;
    int64_t w0 = 0, w1 = 0;
    int32_t maxVwgt = 1;
    for (int32_t u = 0; u < n; ++u) {
        if (side[u] == 0) w0 += g.vwgt[u];
        else w1 += g.vwgt[u];
        if (g.vwgt[u] > maxVwgt) maxVwgt = g.vwgt[u];
    }
    if (w0 <= 0 || w1 <= 0) return;

    const int64_t lim = static_cast<int64_t>(maxImbal * static_cast<double>(g.totalWeight)) + maxVwgt;
    std::vector<int64_t> gain(static_cast<size_t>(n), 0);
    IndexedMaxHeap h0(n), h1(n);
    std::vector<int32_t> locked(static_cast<size_t>(n), 0);
    std::vector<int32_t> moved;
    moved.reserve(static_cast<size_t>(n));

    for (int32_t pass = 1; pass <= maxPasses; ++pass) {
        int64_t cut = 0;
        h0.Clear();
        h1.Clear();
        for (int32_t u = 0; u < n; ++u) {
            int64_t ext = 0, inW = 0;
            uint8_t su = side[u];
            for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                if (side[g.adj[p]] != su) ext += g.ewgt[p];
                else inW += g.ewgt[p];
            }
            gain[u] = ext - inW;
            cut += ext;
            if (ext > 0) {
                if (su == 0) h0.PushOrUpdate(u, gain[u]);
                else h1.PushOrUpdate(u, gain[u]);
            }
        }
        cut /= 2;
        int64_t bestCut = cut;
        int64_t bestDiff = std::llabs(w0 - w1);
        size_t bestPos = 0;
        moved.clear();
        int32_t negSteps = 0;

        while (!h0.Empty() || !h1.Empty()) {
            bool can0 = !h0.Empty() && (w1 + g.vwgt[h0.TopVertex()] <= lim) && (w0 > g.vwgt[h0.TopVertex()]);
            bool can1 = !h1.Empty() && (w0 + g.vwgt[h1.TopVertex()] <= lim) && (w1 > g.vwgt[h1.TopVertex()]);
            if (!can0 && !can1) break;
            int32_t pickSide = -1;
            if (can0 && can1) {
                if (w0 > lim && w1 <= lim) pickSide = 0;
                else if (w1 > lim && w0 <= lim) pickSide = 1;
                else pickSide = (h0.TopKey() >= h1.TopKey()) ? 0 : 1;
            } else {
                pickSide = can0 ? 0 : 1;
            }
            int32_t u = (pickSide == 0) ? h0.PopMax() : h1.PopMax();
            if (locked[u] == pass) continue;
            locked[u] = pass;

            int64_t gu = gain[u];
            uint8_t oldS = side[u];
            uint8_t newS = static_cast<uint8_t>(1 - oldS);
            side[u] = newS;
            if (oldS == 0) { w0 -= g.vwgt[u]; w1 += g.vwgt[u]; }
            else { w1 -= g.vwgt[u]; w0 += g.vwgt[u]; }
            cut -= gu;
            moved.push_back(u);

            for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                int32_t v = g.adj[p];
                if (locked[v] == pass) continue;
                int64_t delta = (side[v] == newS) ? (-2LL * g.ewgt[p]) : (2LL * g.ewgt[p]);
                gain[v] += delta;
                if (side[v] == 0) h0.PushOrUpdate(v, gain[v]);
                else h1.PushOrUpdate(v, gain[v]);
            }

            int64_t curDiff = std::llabs(w0 - w1);
            if (w0 <= lim && w1 <= lim && (cut < bestCut || (cut == bestCut && curDiff < bestDiff))) {
                bestCut = cut;
                bestDiff = curDiff;
                bestPos = moved.size();
                negSteps = 0;
            } else if (gu < 0) {
                if (++negSteps >= 32) break;
            }
        }

        for (size_t k = moved.size(); k > bestPos; --k) {
            int32_t u = moved[k - 1];
            if (side[u] == 0) { side[u] = 1; w0 -= g.vwgt[u]; w1 += g.vwgt[u]; }
            else { side[u] = 0; w1 -= g.vwgt[u]; w0 += g.vwgt[u]; }
        }
        if (bestPos == 0) break;
    }
}

// Compute initial vertex separator on coarsest graph via BOTH GGGP+EdgeFM+BipartiteMinCover AND GrowVertexSeparatorDirect!
inline void ComputeInitialSeparator(const WeightedGraph& g, uint64_t seed, double maxImbal,
                                    bool edgeFmBeforeCover,
                                    std::vector<uint8_t>& bestPart,
                                    int64_t& bestWA, int64_t& bestWB, int64_t& bestWS) {
    const int32_t n = g.n;
    SplitMix64 rng(seed);
    bestPart.assign(static_cast<size_t>(n), 2);
    bestWA = bestWB = 0;
    bestWS = g.totalWeight;
    bool bestIsBal = false;
    bool haveAny = false;

    int32_t maxVwgt = 1;
    for (int32_t u = 0; u < n; ++u) {
        if (g.vwgt[u] > maxVwgt) maxVwgt = g.vwgt[u];
    }

    std::vector<int32_t> bfsDist(static_cast<size_t>(n));
    std::vector<int32_t> bfsQ;
    bfsQ.reserve(static_cast<size_t>(n));
    auto farthestFrom = [&](int32_t start) -> int32_t {
        std::fill(bfsDist.begin(), bfsDist.end(), -1);
        bfsQ.clear();
        bfsDist[start] = 0;
        bfsQ.push_back(start);
        int32_t last = start;
        for (size_t qh = 0; qh < bfsQ.size(); ++qh) {
            int32_t u = bfsQ[qh];
            last = u;
            for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                int32_t v = g.adj[p];
                if (bfsDist[v] < 0) {
                    bfsDist[v] = bfsDist[u] + 1;
                    bfsQ.push_back(v);
                }
            }
        }
        return last;
    };

    auto considerCandidate = [&](const std::vector<uint8_t>& candPart, int64_t wA, int64_t wB, int64_t wS) {
        if (wA <= 0 || wB <= 0) return;
        const int64_t ab = wA + wB;
        // Strict minimum side check prevents degenerate 99.9%/0.1% peeling!
        const bool isBal = (std::max(wA, wB) <= static_cast<int64_t>((maxImbal + 0.02) * static_cast<double>(ab)) + maxVwgt) &&
                           (std::min(wA, wB) >= std::max<int64_t>(1, ab / 5));

        if (!haveAny) {
            haveAny = true;
            bestIsBal = isBal;
            bestPart = candPart;
            bestWA = wA;
            bestWB = wB;
            bestWS = wS;
            return;
        }
        if (isBal && !bestIsBal) {
            bestIsBal = true;
            bestPart = candPart;
            bestWA = wA;
            bestWB = wB;
            bestWS = wS;
            return;
        }
        if (!isBal && bestIsBal) return;

        if (isBal) {
            if (wS < bestWS || (wS == bestWS && std::llabs(wA - wB) < std::llabs(bestWA - bestWB))) {
                bestPart = candPart;
                bestWA = wA;
                bestWB = wB;
                bestWS = wS;
            }
        } else {
            // Both unbalanced: strictly prefer better balance ratio first!
            double rCand = static_cast<double>(std::max(wA, wB)) / static_cast<double>(ab);
            double rBest = static_cast<double>(std::max(bestWA, bestWB)) / static_cast<double>(bestWA + bestWB);
            if (rCand < rBest - 1e-6 || (std::fabs(rCand - rBest) <= 1e-6 && wS < bestWS)) {
                bestPart = candPart;
                bestWA = wA;
                bestWB = wB;
                bestWS = wS;
            }
        }
    };

    IndexedMaxHeap growHeap(n);
    std::vector<int64_t> gain(static_cast<size_t>(n), 0);
    std::vector<uint8_t> side(static_cast<size_t>(n), 1);
    std::vector<uint8_t> candPart(static_cast<size_t>(n), 2);

    const double targetFracs[3] = {0.50, 0.45, 0.55};
    const int64_t dirEdges = g.NumDirectedEdges();
    const bool denseCoarse = (dirEdges > 150000);
    const bool veryDenseCoarse = (dirEdges > 500000);
    const bool smallCoarse = (n < 120 && dirEdges < 4000);
    const int32_t nGggp = veryDenseCoarse ? 1 : (denseCoarse ? 2 : (smallCoarse ? 3 : 4));
    const int32_t nGrow = veryDenseCoarse ? 2 : (denseCoarse ? 3 : (smallCoarse ? 3 : 4));

    // Strategy A: GGGP + Exact Bipartite Min-Vertex-Cover (or fast greedy boundary if dense) + 2S/1S FM
    for (int32_t r = 0; r < nGggp; ++r) {
        int32_t seedV = static_cast<int32_t>(rng.Bounded(static_cast<uint32_t>(n)));
        if (r % 2 == 0) seedV = farthestFrom(farthestFrom(seedV));

        std::fill(side.begin(), side.end(), 1);
        growHeap.Clear();
        for (int32_t u = 0; u < n; ++u) {
            int64_t sumE = 0;
            for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) sumE += g.ewgt[p];
            gain[u] = -sumE;
        }
        int64_t targetW = static_cast<int64_t>(targetFracs[r % 3] * static_cast<double>(g.totalWeight));
        int64_t curW0 = 0;
        growHeap.PushOrUpdate(seedV, gain[seedV]);

        int32_t nextUnvisited = 0;
        while (curW0 < targetW && curW0 < g.totalWeight) {
            int32_t u = -1;
            if (!growHeap.Empty()) u = growHeap.PopMax();
            else {
                while (nextUnvisited < n && side[nextUnvisited] == 0) ++nextUnvisited;
                if (nextUnvisited >= n) break;
                u = nextUnvisited;
            }
            if (side[u] == 0) continue;
            if (curW0 > 0 && curW0 + g.vwgt[u] >= g.totalWeight) break;
            side[u] = 0;
            curW0 += g.vwgt[u];
            for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                int32_t v = g.adj[p];
                if (side[v] == 1) {
                    gain[v] += 2LL * g.ewgt[p];
                    growHeap.PushOrUpdate(v, gain[v]);
                }
            }
        }

        int64_t wA = 0, wB = 0, wS = 0;
        if (!denseCoarse) {
            if (edgeFmBeforeCover) RefineEdgeBisectionFM(g, side, maxImbal, 2);
            BipartiteMinVertexCover(g, side, candPart, wA, wB, wS);
        } else {
            // Fast O(|E|) boundary cover when coarse graph has >150K edges (e.g., mouse_gene)
            candPart = side;
            int64_t bdW0 = 0, bdW1 = 0;
            std::vector<uint8_t> isBd(static_cast<size_t>(n), 0);
            for (int32_t u = 0; u < n; ++u) {
                for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
                    if (side[g.adj[p]] != side[u]) { isBd[u] = 1; break; }
                }
                if (isBd[u]) {
                    if (side[u] == 0) bdW0 += g.vwgt[u];
                    else bdW1 += g.vwgt[u];
                }
            }
            uint8_t sepSide = (bdW0 <= bdW1) ? 0 : 1;
            for (int32_t u = 0; u < n; ++u) {
                if (isBd[u] && side[u] == sepSide) candPart[u] = 2;
                if (candPart[u] == 0) wA += g.vwgt[u];
                else if (candPart[u] == 1) wB += g.vwgt[u];
                else wS += g.vwgt[u];
            }
        }
        if (wA > 0 && wB > 0) {
            RefineVertexSeparatorFM(g, candPart, wA, wB, wS, maxImbal, 3);
            RefineVertexSeparator1Sided(g, candPart, wA, wB, wS, maxImbal, 2);
            considerCandidate(candPart, wA, wB, wS);
        }
    }

    // Strategy B: Direct Vertex-Separator Growing + 2S/1S FM (excels on dense 3D/DFT/bio graphs!)
    for (int32_t r = 0; r < nGrow; ++r) {
        int32_t seedV = static_cast<int32_t>(rng.Bounded(static_cast<uint32_t>(n)));
        if (r < 4) seedV = farthestFrom(farthestFrom(seedV));

        int64_t wA = 0, wB = 0, wS = 0;
        GrowVertexSeparatorDirect(g, seedV, targetFracs[r % 3], candPart, wA, wB, wS);
        if (wA > 0 && wB > 0) {
            RefineVertexSeparatorFM(g, candPart, wA, wB, wS, maxImbal, 3);
            RefineVertexSeparator1Sided(g, candPart, wA, wB, wS, maxImbal, 2);
            considerCandidate(candPart, wA, wB, wS);
        }
    }
}

struct BisectionResult {
    std::vector<uint8_t> part;
    int64_t wA = 0;
    int64_t wB = 0;
    int64_t wS = 0;
    bool valid = false;
};

// Single multilevel vertex-separator bisection trial with density-guarded coarsening + 2S/1S FM + Wide-Flow!
inline BisectionResult BisectMultilevelSingle(const WeightedGraph& g, uint64_t seed,
                                              double maxImbal, bool enableWideFlow,
                                              bool wideFlowAllDepths, bool edgeFmBeforeCover) {
    BisectionResult res;
    if (g.n <= 4) return res;

    std::vector<WeightedGraph> coarseGraphs;
    std::vector<std::vector<int32_t>> maps;
    coarseGraphs.reserve(24);
    maps.reserve(24);

    const WeightedGraph* cur = &g;
    const int32_t coarseStopN = 160;

    for (int32_t lvl = 0; lvl < 24 && cur->n > coarseStopN; ++lvl) {
        // Density guard: NEVER over-coarsen a high-degree graph (Ga19, Si41, mouse_gene) into a clique!
        double curDens = (cur->n > 1)
            ? static_cast<double>(cur->NumDirectedEdges()) / (static_cast<double>(cur->n) * (cur->n - 1))
            : 1.0;
        if (cur->n <= 1500 && curDens > 0.12) break;
        if (cur->n <= 3500 && curDens > 0.25) break;

        std::vector<int32_t> f2c;
        WeightedGraph cg = CoarsenGraph(*cur, HashU64(seed + static_cast<uint64_t>(lvl) * 1315423911ULL), f2c);
        if (cg.n >= static_cast<int32_t>(0.88 * cur->n) || cg.n <= 2) break;
        maps.push_back(std::move(f2c));
        coarseGraphs.push_back(std::move(cg));
        cur = &coarseGraphs.back();
    }

    std::vector<uint8_t> part;
    int64_t wA = 0, wB = 0, wS = 0;
    ComputeInitialSeparator(*cur, HashU64(seed ^ 0x55aa55aaULL), maxImbal, edgeFmBeforeCover, part, wA, wB, wS);

    const double fineAvgDeg = static_cast<double>(g.NumDirectedEdges()) / std::max<int32_t>(1, g.n);
    const bool isDenseFine = (fineAvgDeg > 120.0);

    for (int32_t lvl = static_cast<int32_t>(coarseGraphs.size()) - 1; lvl >= 0; --lvl) {
        const WeightedGraph& fineG = (lvl == 0) ? g : coarseGraphs[lvl - 1];
        const std::vector<int32_t>& f2c = maps[lvl];
        std::vector<uint8_t> finePart(static_cast<size_t>(fineG.n));
        for (int32_t u = 0; u < fineG.n; ++u) finePart[u] = part[f2c[u]];
        part.swap(finePart);

        int32_t fmPasses = isDenseFine ? 2 : ((lvl == 0) ? 4 : 3);
        int32_t s1Sweeps = isDenseFine ? 2 : ((lvl <= 2) ? 4 : 2);
        RefineVertexSeparatorFM(fineG, part, wA, wB, wS, maxImbal, fmPasses);
        RefineVertexSeparator1Sided(fineG, part, wA, wB, wS, maxImbal, s1Sweeps);
        bool doFlow = enableWideFlow && (lvl <= 2 || (wideFlowAllDepths && lvl <= 4 && fineG.n <= 30000));
        if (doFlow) {
            RefineSeparatorWideFlow(fineG, part, wA, wB, wS, maxImbal, 10000, 80000);
            if (lvl == 0) {
                RefineVertexSeparatorFM(fineG, part, wA, wB, wS, maxImbal, 2);
                RefineVertexSeparator1Sided(fineG, part, wA, wB, wS, maxImbal, 2);
            }
        }
    }

    if (coarseGraphs.empty()) {
        RefineVertexSeparatorFM(g, part, wA, wB, wS, maxImbal, isDenseFine ? 2 : 4);
        RefineVertexSeparator1Sided(g, part, wA, wB, wS, maxImbal, isDenseFine ? 2 : 4);
        if (enableWideFlow) {
            RefineSeparatorWideFlow(g, part, wA, wB, wS, maxImbal, 10000, 80000);
        }
    }

    // Require genuine balanced split (reject degenerate peeling!)
    if (wA > 0 && wB > 0 && std::min(wA, wB) >= std::max<int64_t>(1, (wA + wB) * 15 / 100)) {
        res.part = std::move(part);
        res.wA = wA;
        res.wB = wB;
        res.wS = wS;
        res.valid = true;
    }
    return res;
}

// Partition-preserving Multilevel V-Cycle (KaHIP-style):
// Coarsens strictly inside (A, B, S) so coarse super-vertices align parallel to the separator sheet,
// then uncoarsens with 2S/1S FM + Wide-Band Dinic Flow. Monotonically non-increasing wS!
inline void RefineBisectionVCycle(const WeightedGraph& g, BisectionResult& best,
                                  uint64_t seed, double maxImbal, bool enableWideFlow) {
    if (!best.valid || g.n < 600) return;
    std::vector<WeightedGraph> coarseGraphs;
    std::vector<std::vector<int32_t>> maps;
    std::vector<uint8_t> curPart = best.part;
    const WeightedGraph* cur = &g;

    for (int32_t lvl = 0; lvl < 14 && cur->n > 200; ++lvl) {
        double curDens = (cur->n > 1)
            ? static_cast<double>(cur->NumDirectedEdges()) / (static_cast<double>(cur->n) * (cur->n - 1))
            : 1.0;
        if (cur->n <= 1500 && curDens > 0.14) break;
        std::vector<int32_t> f2c;
        WeightedGraph cg = CoarsenGraph(*cur, HashU64(seed + static_cast<uint64_t>(lvl) * 2654435761ULL), f2c, &curPart);
        if (cg.n >= static_cast<int32_t>(0.88 * cur->n) || cg.n <= 4) break;
        std::vector<uint8_t> nextPart(static_cast<size_t>(cg.n), 0);
        for (int32_t u = 0; u < cur->n; ++u) nextPart[f2c[u]] = curPart[u];
        curPart.swap(nextPart);
        maps.push_back(std::move(f2c));
        coarseGraphs.push_back(std::move(cg));
        cur = &coarseGraphs.back();
    }
    if (coarseGraphs.empty()) return;

    int64_t wA = best.wA, wB = best.wB, wS = best.wS;
    RefineVertexSeparatorFM(*cur, curPart, wA, wB, wS, maxImbal, 3);
    RefineVertexSeparator1Sided(*cur, curPart, wA, wB, wS, maxImbal, 3);

    for (int32_t lvl = static_cast<int32_t>(coarseGraphs.size()) - 1; lvl >= 0; --lvl) {
        const WeightedGraph& fineG = (lvl == 0) ? g : coarseGraphs[lvl - 1];
        const std::vector<int32_t>& f2c = maps[lvl];
        std::vector<uint8_t> finePart(static_cast<size_t>(fineG.n));
        for (int32_t u = 0; u < fineG.n; ++u) finePart[u] = curPart[f2c[u]];
        curPart.swap(finePart);

        RefineVertexSeparatorFM(fineG, curPart, wA, wB, wS, maxImbal, (lvl == 0) ? 3 : 2);
        RefineVertexSeparator1Sided(fineG, curPart, wA, wB, wS, maxImbal, (lvl <= 2) ? 4 : 2);
        if (enableWideFlow && lvl <= 1) {
            RefineSeparatorWideFlow(fineG, curPart, wA, wB, wS, maxImbal, 10000, 80000);
            if (lvl == 0) RefineVertexSeparatorFM(fineG, curPart, wA, wB, wS, maxImbal, 2);
        }
    }

    if (wA > 0 && wB > 0 && std::min(wA, wB) >= std::max<int64_t>(1, (wA + wB) * 15 / 100)) {
        if (wS < best.wS || (wS == best.wS && std::llabs(wA - wB) < std::llabs(best.wA - best.wB))) {
            best.part = std::move(curPart);
            best.wA = wA;
            best.wB = wB;
            best.wS = wS;
        }
    }
}

// Boundary-aware Exact Minimum Degree with Supervariable Absorption + Soft Front-Affinity.
// Soft front-affinity (softFrontBonus > 0) gives active-front vertices a small degree bonus so leaves
// sweep smoothly into cohesive supernodes (slashing n_sup) without bloating fill like hard connected mode!
inline void OrderLeafHaloMD(const WeightedGraph& g,
                            int32_t nHalo, const std::vector<int32_t>& haloWgt,
                            const std::vector<int64_t>& haloPtr, const std::vector<int32_t>& haloIds,
                            const std::vector<int32_t>& localToCore, int32_t* outOrder,
                            int32_t softFrontBonus = 0) {
    const int32_t m = g.n;
    if (m <= 0) return;
    if (m == 1) {
        outOrder[0] = localToCore[0];
        return;
    }

    const bool denseSkip = (m > 2500) ||
                           (m > 180 && g.NumDirectedEdges() > static_cast<int64_t>(m) * (m - 1) * 18 / 100);
    if (denseSkip) {
        std::vector<int32_t> ord(static_cast<size_t>(m));
        std::iota(ord.begin(), ord.end(), 0);
        std::sort(ord.begin(), ord.end(), [&](int32_t a, int32_t b) {
            int64_t da = (g.ptr[a + 1] - g.ptr[a]) + (nHalo > 0 ? (haloPtr[a + 1] - haloPtr[a]) : 0);
            int64_t db = (g.ptr[b + 1] - g.ptr[b]) + (nHalo > 0 ? (haloPtr[b + 1] - haloPtr[b]) : 0);
            return (da != db) ? (da < db) : (a < b);
        });
        for (int32_t i = 0; i < m; ++i) outOrder[i] = localToCore[ord[i]];
        return;
    }

    const int32_t totalNodes = m + nHalo;
    std::vector<std::vector<int32_t>> varAdj(static_cast<size_t>(m));
    std::vector<std::vector<int32_t>> varElems(static_cast<size_t>(m));
    std::vector<std::vector<int32_t>> members(static_cast<size_t>(m));
    std::vector<int32_t> nodeWgt(static_cast<size_t>(totalNodes), 1);
    std::vector<uint8_t> aliveVar(static_cast<size_t>(m), 1);
    std::vector<int64_t> extDeg(static_cast<size_t>(m), 0);

    for (int32_t u = 0; u < m; ++u) {
        nodeWgt[u] = g.vwgt[u];
        members[u].push_back(u);
    }
    for (int32_t h = 0; h < nHalo; ++h) nodeWgt[m + h] = haloWgt[h];

    for (int32_t u = 0; u < m; ++u) {
        int64_t dInt = g.ptr[u + 1] - g.ptr[u];
        int64_t dHal = (nHalo > 0) ? (haloPtr[u + 1] - haloPtr[u]) : 0;
        varAdj[u].reserve(static_cast<size_t>(dInt + dHal));
        int64_t degSum = 0;
        for (int64_t p = g.ptr[u]; p < g.ptr[u + 1]; ++p) {
            int32_t v = g.adj[p];
            varAdj[u].push_back(v);
            degSum += nodeWgt[v];
        }
        if (nHalo > 0) {
            for (int64_t p = haloPtr[u]; p < haloPtr[u + 1]; ++p) {
                int32_t hv = m + haloIds[p];
                varAdj[u].push_back(hv);
                degSum += nodeWgt[hv];
            }
        }
        extDeg[u] = degSum;
    }

    IndexedMaxHeap pq(m);
    std::vector<uint8_t> inFront(static_cast<size_t>(m), 0);
    const int64_t avgLeafDeg = (m > 0) ? (g.NumDirectedEdges() / m) : 0;
    const int64_t bonus = (softFrontBonus > 0)
        ? std::max<int64_t>(softFrontBonus, avgLeafDeg / 2)
        : 0LL;
    auto scoreOf = [&](int32_t v, bool isPrev) -> int64_t {
        int64_t eff = extDeg[v] - (inFront[v] ? bonus : 0LL);
        return -(eff * 4 + (inFront[v] ? 0 : 2) + (isPrev ? 0 : 1));
    };
    for (int32_t u = 0; u < m; ++u) {
        pq.PushOrUpdate(u, scoreOf(u, false));
    }

    std::vector<std::vector<int32_t>> elemVars;
    std::vector<uint8_t> elemAlive;
    elemVars.reserve(static_cast<size_t>(m));
    elemAlive.reserve(static_cast<size_t>(m));

    std::vector<int32_t> markStamp(static_cast<size_t>(totalNodes), 0);
    int32_t curStamp = 0;
    std::vector<int32_t> touchedVars;
    std::vector<int32_t> prevFrontVars;
    touchedVars.reserve(static_cast<size_t>(m));
    prevFrontVars.reserve(static_cast<size_t>(m));

    int32_t outPos = 0;

    while (!pq.Empty()) {
        int32_t p = pq.PopMax();
        if (!aliveVar[p]) continue;

        aliveVar[p] = 0;
        for (int32_t origLocal : members[p]) {
            outOrder[outPos++] = localToCore[origLocal];
        }

        for (int32_t pv : prevFrontVars) {
            if (aliveVar[pv]) {
                pq.PushOrUpdate(pv, scoreOf(pv, false));
            }
        }
        prevFrontVars.clear();

        const int32_t eId = static_cast<int32_t>(elemVars.size());
        elemVars.emplace_back();
        elemAlive.push_back(1);
        auto& eList = elemVars.back();

        ++curStamp;
        markStamp[p] = curStamp;
        for (int32_t v : varAdj[p]) {
            if ((v >= m || aliveVar[v]) && markStamp[v] != curStamp) {
                markStamp[v] = curStamp;
                eList.push_back(v);
            }
        }
        for (int32_t el : varElems[p]) {
            if (!elemAlive[el]) continue;
            elemAlive[el] = 0;
            for (int32_t v : elemVars[el]) {
                if ((v >= m || aliveVar[v]) && markStamp[v] != curStamp) {
                    markStamp[v] = curStamp;
                    eList.push_back(v);
                }
            }
            elemVars[el].clear();
        }
        varAdj[p].clear();
        varElems[p].clear();

        if (eList.empty()) {
            elemAlive[eId] = 0;
            continue;
        }

        touchedVars.clear();
        for (int32_t v : eList) {
            if (v < m && aliveVar[v]) {
                touchedVars.push_back(v);
                auto& va = varAdj[v];
                size_t wIdx = 0;
                for (int32_t nb : va) {
                    if ((nb >= m || aliveVar[nb]) && markStamp[nb] != curStamp) {
                        va[wIdx++] = nb;
                    }
                }
                va.resize(wIdx);

                auto& ve = varElems[v];
                size_t eIdx = 0;
                for (int32_t el : ve) {
                    if (elemAlive[el]) ve[eIdx++] = el;
                }
                ve.resize(eIdx);
                ve.push_back(eId);
            }
        }

        if (touchedVars.size() > 1) {
            struct Sig {
                uint64_t h;
                uint32_t szA;
                uint32_t szE;
                int32_t v;
            };
            std::vector<Sig> sigs;
            sigs.reserve(touchedVars.size());
            for (int32_t v : touchedVars) {
                uint64_t h = 0;
                for (int32_t nb : varAdj[v]) h ^= HashU64(static_cast<uint64_t>(nb));
                for (int32_t el : varElems[v]) h ^= HashU64(static_cast<uint64_t>(el) + 0x100000000ULL);
                sigs.push_back({h, static_cast<uint32_t>(varAdj[v].size()), static_cast<uint32_t>(varElems[v].size()), v});
            }
            std::sort(sigs.begin(), sigs.end(), [](const Sig& a, const Sig& b) {
                if (a.szA != b.szA) return a.szA < b.szA;
                if (a.szE != b.szE) return a.szE < b.szE;
                if (a.h != b.h) return a.h < b.h;
                return a.v < b.v;
            });

            size_t i = 0;
            while (i < sigs.size()) {
                size_t j = i + 1;
                while (j < sigs.size() && sigs[j].szA == sigs[i].szA &&
                       sigs[j].szE == sigs[i].szE && sigs[j].h == sigs[i].h) {
                    ++j;
                }
                if (j - i > 1) {
                    for (size_t k = i; k < j; ++k) {
                        int32_t vk = sigs[k].v;
                        std::sort(varAdj[vk].begin(), varAdj[vk].end());
                        std::sort(varElems[vk].begin(), varElems[vk].end());
                    }
                    for (size_t k = i; k < j; ++k) {
                        int32_t rep = sigs[k].v;
                        if (!aliveVar[rep]) continue;
                        for (size_t q = k + 1; q < j; ++q) {
                            int32_t cand = sigs[q].v;
                            if (!aliveVar[cand]) continue;
                            if (varAdj[rep] == varAdj[cand] && varElems[rep] == varElems[cand]) {
                                aliveVar[cand] = 0;
                                pq.Remove(cand);
                                nodeWgt[rep] += nodeWgt[cand];
                                members[rep].insert(members[rep].end(), members[cand].begin(), members[cand].end());
                                members[cand].clear();
                                varAdj[cand].clear();
                                varElems[cand].clear();
                            }
                        }
                    }
                }
                i = j;
            }

            size_t wIdx = 0;
            for (int32_t v : eList) {
                if (v >= m || aliveVar[v]) eList[wIdx++] = v;
            }
            eList.resize(wIdx);
        }

        for (int32_t v : touchedVars) {
            if (!aliveVar[v]) continue;
            ++curStamp;
            markStamp[v] = curStamp;
            int64_t deg = 0;
            for (int32_t nb : varAdj[v]) {
                if ((nb >= m || aliveVar[nb]) && markStamp[nb] != curStamp) {
                    markStamp[nb] = curStamp;
                    deg += nodeWgt[nb];
                }
            }
            for (int32_t el : varElems[v]) {
                if (!elemAlive[el]) continue;
                for (int32_t nb : elemVars[el]) {
                    if ((nb >= m || aliveVar[nb]) && markStamp[nb] != curStamp) {
                        markStamp[nb] = curStamp;
                        deg += nodeWgt[nb];
                    }
                }
            }
            extDeg[v] = deg;
            inFront[v] = 1;
            pq.PushOrUpdate(v, scoreOf(v, true));
            prevFrontVars.push_back(v);
        }
    }
}

struct Subproblem {
    WeightedGraph g;
    std::vector<int32_t> localToCore;
    int32_t nHalo = 0;
    std::vector<int32_t> haloWgt;
    std::vector<int64_t> haloPtr;
    std::vector<int32_t> haloIds;
};

inline Subproblem ExtractSubproblem(const Subproblem& parent, const std::vector<uint8_t>& part,
                                    uint8_t targetPart, bool addSepAsHalo) {
    Subproblem ch;
    const WeightedGraph& pg = parent.g;
    const int32_t pn = pg.n;

    std::vector<int32_t> p2c(static_cast<size_t>(pn), -1);
    int32_t cn = 0;
    for (int32_t u = 0; u < pn; ++u) {
        if (part[u] == targetPart) p2c[u] = cn++;
    }
    ch.g.n = cn;
    ch.localToCore.resize(static_cast<size_t>(cn));
    ch.g.vwgt.resize(static_cast<size_t>(cn));
    ch.g.totalWeight = 0;
    for (int32_t u = 0; u < pn; ++u) {
        int32_t cu = p2c[u];
        if (cu >= 0) {
            ch.localToCore[cu] = parent.localToCore[u];
            ch.g.vwgt[cu] = pg.vwgt[u];
            ch.g.totalWeight += pg.vwgt[u];
        }
    }

    ch.g.ptr.resize(static_cast<size_t>(cn + 1), 0);
    for (int32_t u = 0; u < pn; ++u) {
        int32_t cu = p2c[u];
        if (cu < 0) continue;
        int64_t cnt = 0;
        for (int64_t p = pg.ptr[u]; p < pg.ptr[u + 1]; ++p) {
            if (p2c[pg.adj[p]] >= 0) ++cnt;
        }
        ch.g.ptr[cu + 1] = ch.g.ptr[cu] + cnt;
    }
    ch.g.adj.resize(static_cast<size_t>(ch.g.ptr[cn]));
    ch.g.ewgt.resize(static_cast<size_t>(ch.g.ptr[cn]));
    for (int32_t u = 0; u < pn; ++u) {
        int32_t cu = p2c[u];
        if (cu < 0) continue;
        int64_t dst = ch.g.ptr[cu];
        for (int64_t p = pg.ptr[u]; p < pg.ptr[u + 1]; ++p) {
            int32_t cv = p2c[pg.adj[p]];
            if (cv >= 0) {
                ch.g.adj[dst] = cv;
                ch.g.ewgt[dst] = pg.ewgt[p];
                ++dst;
            }
        }
    }

    constexpr int32_t MAX_HALO_KEEP = 1024;
    if (cn > 0) {
        std::vector<int32_t> oldHaloMap(static_cast<size_t>(parent.nHalo), -1);
        std::vector<int32_t> sepHaloMap(static_cast<size_t>(pn), -1);
        ch.haloWgt.reserve(256);

        for (int32_t u = 0; u < pn; ++u) {
            if (p2c[u] < 0) continue;
            if (parent.nHalo > 0) {
                for (int64_t p = parent.haloPtr[u]; p < parent.haloPtr[u + 1]; ++p) {
                    int32_t oh = parent.haloIds[p];
                    if (oldHaloMap[oh] == -1 && static_cast<int32_t>(ch.haloWgt.size()) < MAX_HALO_KEEP) {
                        oldHaloMap[oh] = static_cast<int32_t>(ch.haloWgt.size());
                        ch.haloWgt.push_back(parent.haloWgt[oh]);
                    }
                }
            }
            if (addSepAsHalo) {
                for (int64_t p = pg.ptr[u]; p < pg.ptr[u + 1]; ++p) {
                    int32_t v = pg.adj[p];
                    if (part[v] == 2 && sepHaloMap[v] == -1 &&
                        static_cast<int32_t>(ch.haloWgt.size()) < MAX_HALO_KEEP) {
                        sepHaloMap[v] = static_cast<int32_t>(ch.haloWgt.size());
                        ch.haloWgt.push_back(pg.vwgt[v]);
                    }
                }
            }
        }

        ch.nHalo = static_cast<int32_t>(ch.haloWgt.size());
        if (ch.nHalo > 0) {
            ch.haloPtr.resize(static_cast<size_t>(cn + 1), 0);
            ch.haloIds.reserve(static_cast<size_t>(cn * 4 + 64));
            for (int32_t u = 0; u < pn; ++u) {
                int32_t cu = p2c[u];
                if (cu < 0) continue;
                if (parent.nHalo > 0) {
                    for (int64_t p = parent.haloPtr[u]; p < parent.haloPtr[u + 1]; ++p) {
                        int32_t nh = oldHaloMap[parent.haloIds[p]];
                        if (nh >= 0) ch.haloIds.push_back(nh);
                    }
                }
                if (addSepAsHalo) {
                    for (int64_t p = pg.ptr[u]; p < pg.ptr[u + 1]; ++p) {
                        int32_t v = pg.adj[p];
                        if (part[v] == 2 && sepHaloMap[v] >= 0) {
                            ch.haloIds.push_back(sepHaloMap[v]);
                        }
                    }
                }
                ch.haloPtr[cu + 1] = static_cast<int64_t>(ch.haloIds.size());
            }
        }
    }
    return ch;
}

struct NdConfig {
    int32_t leafN = 56;
    int64_t leafW = 72;
    int32_t softFrontBonus = 4;
    int32_t maxTrials0 = 8;
    int32_t deepTrials = 2;
    bool enableVCycle = true;
    bool wideFlowAllDepths = true;
    bool edgeFmBeforeCover = true;
    double maxImbal = 0.58;
    bool has2x2 = false;
};

inline NdConfig BuildNdConfig(const SmoOptions& opts, bool has2x2Pairs) {
    NdConfig cfg;
    cfg.has2x2 = has2x2Pairs;
    cfg.leafN = has2x2Pairs ? std::max<int32_t>(std::clamp<int32_t>(opts.leafN, 16, 1024), 100)
                            : std::clamp<int32_t>(opts.leafN, 16, 1024);
    cfg.leafW = has2x2Pairs ? std::max<int64_t>(std::clamp<int64_t>(opts.leafW, 16, 4096), 120)
                            : std::clamp<int64_t>(opts.leafW, 16, 4096);
    cfg.softFrontBonus = has2x2Pairs ? std::min<int32_t>(std::clamp<int32_t>(opts.softFrontBonus, 0, 16), 2)
                                     : std::clamp<int32_t>(opts.softFrontBonus, 0, 16);
    cfg.maxTrials0 = std::clamp<int32_t>(opts.maxTrials0, 1, 16);
    cfg.deepTrials = std::clamp<int32_t>(opts.deepTrials, 1, 4);
    cfg.enableVCycle = opts.enableVCycle;
    cfg.wideFlowAllDepths = opts.wideFlowAllDepths;
    cfg.edgeFmBeforeCover = opts.edgeFmBeforeCover;
    cfg.maxImbal = has2x2Pairs ? 0.55 : std::clamp<double>(opts.maxImbal, 0.51, 0.65);
    return cfg;
}

inline void NestedDissectionRecursive(Subproblem sub, int32_t depth, uint64_t branchId,
                                      ScopedThreadPool& pool, int32_t availThreads,
                                      const NdConfig& cfg, int32_t* outOrder) {
    const int32_t n = sub.g.n;
    if (n <= 0) return;

    // Stopping criteria: leaf subgraph or dense near-clique -> Soft Front-Affinity Halo-MD!
    const int64_t dirE = sub.g.NumDirectedEdges();
    const bool isDenseSmall =
        (n <= 600 && dirE > static_cast<int64_t>(n) * (n - 1) * 45 / 100) ||
        (n <= 1500 && dirE > static_cast<int64_t>(n) * (n - 1) * 30 / 100);
    if (n <= cfg.leafN || sub.g.totalWeight <= cfg.leafW || depth >= 24 || isDenseSmall) {
        int32_t leafBonus = (sub.g.totalWeight <= cfg.leafW * 3) ? cfg.softFrontBonus : 0;
        OrderLeafHaloMD(sub.g, sub.nHalo, sub.haloWgt, sub.haloPtr, sub.haloIds, sub.localToCore, outOrder, leafBonus);
        return;
    }

    // Parallel multi-trial bisection (guarded for small & dense high-avgDeg graphs)
    const double avgDeg = static_cast<double>(dirE) / std::max<int32_t>(1, n);
    int32_t cap0 = (avgDeg > 200.0) ? 2 : ((avgDeg > 60.0) ? 4 : cfg.maxTrials0);
    int32_t nTrials = 1;
    if (depth == 0 && n >= 2500) nTrials = std::min<int32_t>(std::max<int32_t>(1, availThreads), cap0);
    else if (depth == 1 && n >= 3000) nTrials = std::min<int32_t>(std::max<int32_t>(1, availThreads), (avgDeg > 60.0) ? 1 : 4);
    else if (depth == 2 && n >= 4000) nTrials = std::min<int32_t>(std::max<int32_t>(1, availThreads), (avgDeg > 60.0) ? 1 : 2);
    else if (depth >= 3 && (cfg.has2x2 ? (n >= 2500) : (depth <= 4 && n >= 8000)) &&
             avgDeg < 20.0 && cfg.deepTrials > 1) {
        nTrials = cfg.deepTrials;
    }
    else if (depth == 0 && n >= 1200) nTrials = std::min<int32_t>(std::max<int32_t>(1, availThreads), 2);

    const double maxImbal = cfg.maxImbal;
    const bool useWideFlow = cfg.wideFlowAllDepths
        ? ((cfg.has2x2 ? (n >= 2000) : (n >= 4000)) && avgDeg < 35.0 &&
           (depth <= 3 || ((cfg.has2x2 || depth <= 5) && n <= 50000)))
        : (depth <= 3 && n >= 2000 && avgDeg < 35.0);

    std::vector<BisectionResult> trials(static_cast<size_t>(nTrials));
    uint64_t baseSeed = HashU64((static_cast<uint64_t>(depth) << 40) ^ (branchId * 0x9e3779b97f4a7c15ULL) ^ 0x123456789abcdefULL);

    if (nTrials > 1 && availThreads > 1) {
        pool.ParallelIndex(nTrials, [&](int32_t t) {
            uint64_t s = HashU64(baseSeed ^ (static_cast<uint64_t>(t + 1) * 0xbf58476d1ce4e5b9ULL));
            trials[t] = BisectMultilevelSingle(sub.g, s, maxImbal, useWideFlow, cfg.wideFlowAllDepths, cfg.edgeFmBeforeCover);
        });
    } else {
        for (int32_t t = 0; t < nTrials; ++t) {
            uint64_t s = HashU64(baseSeed ^ (static_cast<uint64_t>(t + 1) * 0xbf58476d1ce4e5b9ULL));
            trials[t] = BisectMultilevelSingle(sub.g, s, maxImbal, useWideFlow, cfg.wideFlowAllDepths, cfg.edgeFmBeforeCover);
        }
    }

    int32_t bestT = -1;
    for (int32_t t = 0; t < nTrials; ++t) {
        if (!trials[t].valid) continue;
        if (bestT == -1) { bestT = t; continue; }
        const auto& a = trials[t];
        const auto& b = trials[bestT];
        if (a.wS < b.wS || (a.wS == b.wS && std::llabs(a.wA - a.wB) < std::llabs(b.wA - b.wB))) {
            bestT = t;
        }
    }

    if (bestT == -1 || trials[bestT].wS > (sub.g.totalWeight * 65) / 100) {
        OrderLeafHaloMD(sub.g, sub.nHalo, sub.haloWgt, sub.haloPtr, sub.haloIds, sub.localToCore, outOrder, 0);
        return;
    }

    // Partition-preserving V-Cycle refinement on top 2 levels (monotonically improves separators!)
    if (cfg.enableVCycle && depth <= 1 && n >= 2000 && avgDeg < 150.0) {
        RefineBisectionVCycle(sub.g, trials[bestT], HashU64(baseSeed ^ 0xabcdef0123456789ULL), maxImbal, useWideFlow);
    }

    const std::vector<uint8_t> bestPart = std::move(trials[bestT].part);
    trials.clear();

    int32_t cntA = 0, cntB = 0, cntS = 0;
    for (int32_t u = 0; u < n; ++u) {
        if (bestPart[u] == 0) ++cntA;
        else if (bestPart[u] == 1) ++cntB;
        else ++cntS;
    }

    Subproblem subA = ExtractSubproblem(sub, bestPart, 0, true);
    Subproblem subB = ExtractSubproblem(sub, bestPart, 1, true);
    Subproblem subS = ExtractSubproblem(sub, bestPart, 2, false);

    {
        Subproblem empty;
        std::swap(sub, empty);
    }

    auto orderSep = [&](int32_t sepThreads) {
        if (cntS <= 0) return;
        if (cntS > 400 && depth < 16) {
            NestedDissectionRecursive(std::move(subS), depth + 2, (branchId * 3ULL) + 7ULL,
                                      pool, sepThreads, cfg, outOrder + cntA + cntB);
        } else {
            OrderLeafHaloMD(subS.g, subS.nHalo, subS.haloWgt, subS.haloPtr, subS.haloIds,
                            subS.localToCore, outOrder + cntA + cntB, cfg.softFrontBonus);
            Subproblem emptyS;
            std::swap(subS, emptyS);
        }
    };

    if (availThreads >= 3 && cntS > 400 && cntA > 200 && cntB > 200) {
        int32_t tS = std::max<int32_t>(1, availThreads / 4);
        int32_t tAB = std::max<int32_t>(1, (availThreads - tS) / 2);
        pool.ParallelIndex(3, [&](int32_t taskIdx) {
            if (taskIdx == 0) {
                NestedDissectionRecursive(std::move(subA), depth + 1, (branchId << 1) | 1ULL,
                                          pool, tAB, cfg, outOrder);
            } else if (taskIdx == 1) {
                NestedDissectionRecursive(std::move(subB), depth + 1, (branchId << 1) | 2ULL,
                                          pool, tAB, cfg, outOrder + cntA);
            } else {
                orderSep(tS);
            }
        });
    } else {
        orderSep(std::max<int32_t>(1, availThreads / 2));
        int32_t childThreads = std::max<int32_t>(1, availThreads / 2);
        if (availThreads > 1 && cntA > 200 && cntB > 200) {
            pool.ParallelIndex(2, [&](int32_t sideIdx) {
                if (sideIdx == 0) {
                    NestedDissectionRecursive(std::move(subA), depth + 1, (branchId << 1) | 1ULL,
                                              pool, childThreads, cfg, outOrder);
                } else {
                    NestedDissectionRecursive(std::move(subB), depth + 1, (branchId << 1) | 2ULL,
                                              pool, childThreads, cfg, outOrder + cntA);
                }
            });
        } else {
            NestedDissectionRecursive(std::move(subA), depth + 1, (branchId << 1) | 1ULL,
                                      pool, 1, cfg, outOrder);
            NestedDissectionRecursive(std::move(subB), depth + 1, (branchId << 1) | 2ULL,
                                      pool, 1, cfg, outOrder + cntA);
        }
    }
}

}  // namespace detail

inline std::vector<int32_t> OrderCoreGraph(const WeightedGraph& core, const SmoOptions& opts,
                                           ScopedThreadPool& pool, bool has2x2Pairs = false) {
    const int32_t n = core.n;
    std::vector<int32_t> order;
    order.reserve(static_cast<size_t>(n));
    if (n <= 0) return order;

    std::vector<int32_t> compId(static_cast<size_t>(n), -1);
    std::vector<std::vector<int32_t>> comps;
    std::vector<int32_t> bfsQ;
    bfsQ.reserve(static_cast<size_t>(n));

    for (int32_t s = 0; s < n; ++s) {
        if (compId[s] != -1) continue;
        int32_t cid = static_cast<int32_t>(comps.size());
        bfsQ.clear();
        compId[s] = cid;
        bfsQ.push_back(s);
        for (size_t qh = 0; qh < bfsQ.size(); ++qh) {
            int32_t u = bfsQ[qh];
            for (int64_t p = core.ptr[u]; p < core.ptr[u + 1]; ++p) {
                int32_t v = core.adj[p];
                if (compId[v] == -1) {
                    compId[v] = cid;
                    bfsQ.push_back(v);
                }
            }
        }
        comps.push_back(bfsQ);
    }

    std::sort(comps.begin(), comps.end(), [](const std::vector<int32_t>& a, const std::vector<int32_t>& b) {
        if (a.size() != b.size()) return a.size() < b.size();
        return a.front() < b.front();
    });

    order.resize(static_cast<size_t>(n));
    std::vector<int32_t> compOffset(comps.size() + 1, 0);
    for (size_t c = 0; c < comps.size(); ++c) {
        compOffset[c + 1] = compOffset[c] + static_cast<int32_t>(comps[c].size());
    }

    const detail::NdConfig cfg = detail::BuildNdConfig(opts, has2x2Pairs);
    std::vector<int32_t> g2l(static_cast<size_t>(n), -1);

    for (size_t c = 0; c < comps.size(); ++c) {
        const auto& verts = comps[c];
        const int32_t cn = static_cast<int32_t>(verts.size());
        int32_t* dst = order.data() + compOffset[c];
        if (cn == 1) { dst[0] = verts[0]; continue; }
        if (cn == 2) { dst[0] = verts[0]; dst[1] = verts[1]; continue; }

        detail::Subproblem sub;
        sub.g.n = cn;
        sub.localToCore = verts;
        sub.g.vwgt.resize(static_cast<size_t>(cn));
        sub.g.ptr.resize(static_cast<size_t>(cn + 1), 0);
        sub.g.totalWeight = 0;

        for (int32_t i = 0; i < cn; ++i) {
            int32_t u = verts[i];
            g2l[u] = i;
            sub.g.vwgt[i] = core.vwgt[u];
            sub.g.totalWeight += core.vwgt[u];
            sub.g.ptr[i + 1] = sub.g.ptr[i] + (core.ptr[u + 1] - core.ptr[u]);
        }
        sub.g.adj.resize(static_cast<size_t>(sub.g.ptr[cn]));
        sub.g.ewgt.resize(static_cast<size_t>(sub.g.ptr[cn]));
        for (int32_t i = 0; i < cn; ++i) {
            int32_t u = verts[i];
            int64_t pos = sub.g.ptr[i];
            for (int64_t p = core.ptr[u]; p < core.ptr[u + 1]; ++p) {
                sub.g.adj[pos] = g2l[core.adj[p]];
                sub.g.ewgt[pos] = core.ewgt[p];
                ++pos;
            }
        }
        for (int32_t u : verts) g2l[u] = -1;

        detail::NestedDissectionRecursive(std::move(sub), 0, static_cast<uint64_t>(c + 1),
                                          pool, pool.NumThreads(), cfg, dst);
    }

    return order;
}

}  // namespace ncs_ext_smo

#endif  // NCS_EXT_SMO_ORDERING_HPP
