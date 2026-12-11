#ifndef NCS_EXT_SMO_MATCHING_HPP
#define NCS_EXT_SMO_MATCHING_HPP

#include "smo_types.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace ncs_ext_smo {

struct MatchingResult {
    std::vector<int32_t> partner;      // partner[i] == i (1x1) or symmetric 2x2 partner[i] = j, partner[j] = i
    std::vector<double> scaleFactors;  // length n, original index space, strictly finite and > 0
    int32_t num2x2Pairs = 0;
    bool usedMc64 = false;
    bool hasWeakSlacks = false;        // true on barrier-regularized IPM KKT (Ruiz fast-path or z0==0 MC64)
    double zeroDiagFrac = 0.0;         // fraction of rows with structurally zero diagonal
};

namespace detail {

// Indexed binary min-heap for MC64 shortest augmenting path (keyed by column id).
struct IndexedMinHeap {
    std::vector<int32_t> heap;  // 1-based binary heap of column indices
    std::vector<int32_t> pos;   // pos[col] = position in heap (0 if absent)
    std::vector<double> dist;   // dist[col]

    explicit IndexedMinHeap(int32_t n) : pos(static_cast<size_t>(n), 0), dist(static_cast<size_t>(n), 0.0) {
        heap.reserve(256);
        heap.push_back(-1);
    }

    inline bool Empty() const { return heap.size() <= 1; }
    inline double MinKey() const { return dist[heap[1]]; }

    inline void Clear(const std::vector<int32_t>& touched) {
        for (int32_t c : touched) pos[c] = 0;
        heap.resize(1);
    }

    inline void SiftUp(int32_t k) {
        int32_t v = heap[k];
        double dv = dist[v];
        while (k > 1) {
            int32_t p = k >> 1;
            int32_t pv = heap[p];
            if (dist[pv] <= dv) break;
            heap[k] = pv;
            pos[pv] = k;
            k = p;
        }
        heap[k] = v;
        pos[v] = k;
    }

    inline void SiftDown(int32_t k) {
        int32_t sz = static_cast<int32_t>(heap.size()) - 1;
        int32_t v = heap[k];
        double dv = dist[v];
        for (;;) {
            int32_t c = k << 1;
            if (c > sz) break;
            if (c < sz && dist[heap[c + 1]] < dist[heap[c]]) ++c;
            int32_t cv = heap[c];
            if (dv <= dist[cv]) break;
            heap[k] = cv;
            pos[cv] = k;
            k = c;
        }
        heap[k] = v;
        pos[v] = k;
    }

    inline void PushOrDecrease(int32_t col, double d) {
        int32_t p = pos[col];
        if (p == 0) {
            dist[col] = d;
            int32_t k = static_cast<int32_t>(heap.size());
            heap.push_back(col);
            pos[col] = k;
            SiftUp(k);
        } else if (d < dist[col]) {
            dist[col] = d;
            SiftUp(p);
        }
    }

    inline int32_t PopMin() {
        int32_t res = heap[1];
        pos[res] = 0;
        int32_t last = heap.back();
        heap.pop_back();
        if (heap.size() > 1) {
            heap[1] = last;
            pos[last] = 1;
            SiftDown(1);
        }
        return res;
    }
};

// Fast parallel symmetric Ruiz infinity-norm equilibration: scales A so max_j |s_i A_ij s_j| ~= 1.
inline void SymmetricRuizScaling(const SmoInputView& input, ScopedThreadPool& pool,
                                 std::vector<double>& scale, int32_t maxIters = 10) {
    const int32_t n = input.n;
    const int64_t* ptr = input.ptr;
    const int32_t* ids = input.ids;
    const double* val = input.val;
    scale.assign(static_cast<size_t>(n), 1.0);
    std::vector<double> rowMax(static_cast<size_t>(n), 0.0);

    for (int32_t iter = 0; iter < maxIters; ++iter) {
        double maxErr = 0.0;
        pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
            for (int32_t i = lo; i < hi; ++i) {
                double si = scale[i];
                double rmax = 0.0;
                for (int64_t p = ptr[i]; p < ptr[i + 1]; ++p) {
                    double v = std::fabs(val[p]) * si * scale[ids[p]];
                    if (v > rmax) rmax = v;
                }
                rowMax[i] = rmax;
            }
        });
        for (int32_t i = 0; i < n; ++i) {
            double r = rowMax[i];
            if (r > 0.0 && std::isfinite(r)) {
                double err = std::fabs(1.0 - r);
                if (err > maxErr) maxErr = err;
                double ns = scale[i] / std::sqrt(r);
                if (ns > 1e-18 && ns < 1e18 && std::isfinite(ns)) {
                    scale[i] = ns;
                }
            }
        }
        if (maxErr < 1e-3) break;
    }
}

}  // namespace detail

inline MatchingResult ComputeAdaptiveMatching(const SmoInputView& input, const SmoOptions& opts,
                                              ScopedThreadPool& pool) {
    const int32_t n = input.n;
    const int64_t* ptr = input.ptr;
    const int32_t* ids = input.ids;
    const double* val = input.val;

    MatchingResult res;
    res.partner.resize(static_cast<size_t>(n));
    for (int32_t i = 0; i < n; ++i) res.partner[i] = i;
    res.scaleFactors.assign(static_cast<size_t>(n), 1.0);
    if (n <= 1) return res;

    // Step 1: Analyze diagonals, row maxes, and detect extreme dense hubs.
    std::vector<double> diagAbs(static_cast<size_t>(n), 0.0);
    std::vector<double> rowMax(static_cast<size_t>(n), 0.0);
    std::vector<int32_t> deg(static_cast<size_t>(n), 0);

    pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
        for (int32_t i = lo; i < hi; ++i) {
            int32_t d = 0;
            double dAbs = 0.0;
            double rMax = 0.0;
            for (int64_t p = ptr[i]; p < ptr[i + 1]; ++p) {
                int32_t j = ids[p];
                double av = std::fabs(val[p]);
                if (av > rMax) rMax = av;
                if (j == i) dAbs = av;
                else ++d;
            }
            deg[i] = d;
            diagAbs[i] = dAbs;
            rowMax[i] = rMax;
        }
    });

    int64_t totalOff = 0;
    for (int32_t i = 0; i < n; ++i) totalOff += deg[i];
    const double avgDeg = static_cast<double>(totalOff) / std::max<int32_t>(1, n);
    const int32_t denseDegThresh = std::max<int32_t>(
        256, std::max<int32_t>(static_cast<int32_t>(3.0 * std::sqrt(static_cast<double>(n))),
                               static_cast<int32_t>(16.0 * avgDeg)));
    std::vector<uint8_t> isDenseHub(static_cast<size_t>(n), 0);
    int32_t denseHubCnt = 0;
    for (int32_t i = 0; i < n; ++i) {
        if (deg[i] > denseDegThresh) {
            isDenseHub[i] = 1;
            ++denseHubCnt;
        }
    }
    if (denseHubCnt > std::max<int32_t>(128, n / 200)) {
        std::fill(isDenseHub.begin(), isDenseHub.end(), 0);
        denseHubCnt = 0;
    }

    int32_t zeroDiagCnt = 0;
    int32_t totalBadDiag = 0;
    int32_t sparseBadDiag = 0;
    for (int32_t i = 0; i < n; ++i) {
        if (diagAbs[i] == 0.0) ++zeroDiagCnt;
    }
    res.zeroDiagFrac = static_cast<double>(zeroDiagCnt) / std::max<int32_t>(1, n);
    // Use 1e-13 when structural zero diagonals exist (keeps boyd1 on Ruiz fast-path);
    // use opts.mc64WeakDiagRatio (1e-8) when z0==0 to detect late-stage barrier-regularized IPM KKT.
    const double weakRatio = (zeroDiagCnt > 0) ? 1e-13 : opts.mc64WeakDiagRatio;
    for (int32_t i = 0; i < n; ++i) {
        bool bad = (diagAbs[i] == 0.0) || (rowMax[i] > 0.0 && diagAbs[i] < weakRatio * rowMax[i]);
        if (bad) {
            ++totalBadDiag;
            if (!isDenseHub[i]) ++sparseBadDiag;
        }
    }

    // When all diagonals are structurally nonzero (z0 == 0), only trigger MC64 if a nontrivial fraction
    // of sparse rows are severely weak (e.g. late-stage IPM KKT c-64/70/71/72/73b/c-big), keeping
    // mildly regularized matrices (c-67, c-73) on the zero-fill Ruiz fast-path.
    const bool skipMc64Mild = (zeroDiagCnt == 0) &&
        (sparseBadDiag < std::max<int32_t>(1, static_cast<int32_t>(opts.mc64MinWeakFrac * static_cast<double>(n))));

    // Fast path 1: No zero diagonals and weak-diagonal count below MC64 threshold.
    if (totalBadDiag == 0 || skipMc64Mild) {
        int32_t weakDiagCnt = 0;
        double minRM = 1e300, maxRM = 0.0;
        for (int32_t i = 0; i < n; ++i) {
            double rm = rowMax[i];
            if (rm > 0.0) {
                if (rm < minRM) minRM = rm;
                if (rm > maxRM) maxRM = rm;
                if (diagAbs[i] < 1e-3 * rm) ++weakDiagCnt;
            }
        }
        double dynR = (minRM > 0.0 && maxRM > 0.0) ? (maxRM / minRM) : 1.0;
        if (weakDiagCnt > n / 20 || (weakDiagCnt > 0 && dynR > 1e4)) {
            detail::SymmetricRuizScaling(input, pool, res.scaleFactors, 10);
            res.hasWeakSlacks = (weakDiagCnt > n / 20);
        }
        return res;
    }

    // Fast path 2: ONLY extreme dense hubs have zero/tiny diagonal (e.g., boyd1 KKT linking constraints).
    if (sparseBadDiag == 0) {
        detail::SymmetricRuizScaling(input, pool, res.scaleFactors, 10);
        return res;
    }

    // Once Full MC64 Path triggers on heavy saddle-point KKT (zeroDiagFrac >= 0.50), include a compact
    // nonzero-diag bus hub block (<= 32 hubs, <= 1M hub edges, without mass deg-1 leaves; e.g. TSOPF_FS_b39_c30)
    // in MC64 dual scaling while keeping boyd2 / HTC_336 / cond-mat-2005 / TSOPF_b300 hubs cleanly isolated!
    if (res.zeroDiagFrac >= 0.50 && denseHubCnt > 0 && denseHubCnt <= 32) {
        int64_t hubEdges = 0;
        int32_t zeroHubCnt = 0;
        int32_t deg1Cnt = 0;
        for (int32_t i = 0; i < n; ++i) {
            if (deg[i] == 1) ++deg1Cnt;
            if (isDenseHub[i]) {
                hubEdges += deg[i];
                if (diagAbs[i] == 0.0) ++zeroHubCnt;
            }
        }
        if (zeroHubCnt == 0 && deg1Cnt < n / 10 && hubEdges <= 1000000LL) {
            std::fill(isDenseHub.begin(), isDenseHub.end(), 0);
            denseHubCnt = 0;
        }
    }

    // Full path: Pre-Equilibrated Symmetric Duff-Koster MC64 Matching + Dual Scaling + 2x2 Cycle Decomposition.
    // Running Symmetric Ruiz equilibration BEFORE MC64 symmetrizes rowMax (~1.0 everywhere), so the MC64
    // cost matrix c(i,j) = -log|A_tilde(i,j)| is symmetric => duals u ~= v => long cycles preserve |A_s(i,j)| ~= 1!
    res.usedMc64 = true;
    if (zeroDiagCnt == 0) res.hasWeakSlacks = true;
    const int64_t nnz = input.nnz;
    std::vector<double> preScale(static_cast<size_t>(n), 1.0);
    detail::SymmetricRuizScaling(input, pool, preScale, 8);

    std::vector<double> eqRowMax(static_cast<size_t>(n), 0.0);
    std::vector<double> logRowMax(static_cast<size_t>(n), 0.0);
    pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
        for (int32_t i = lo; i < hi; ++i) {
            double si = preScale[i];
            double rm = 0.0;
            for (int64_t p = ptr[i]; p < ptr[i + 1]; ++p) {
                int32_t j = ids[p];
                if (!isDenseHub[i] && isDenseHub[j]) continue;
                double v = std::fabs(val[p]) * si * preScale[j];
                if (v > rm) rm = v;
            }
            eqRowMax[i] = rm;
            logRowMax[i] = (rm > 0.0) ? std::log(rm) : 0.0;
        }
    });

    std::vector<int64_t> cPtr(static_cast<size_t>(n + 1), 0);
    for (int32_t i = 0; i < n; ++i) {
        int64_t cnt = 0;
        if (!isDenseHub[i] && eqRowMax[i] > 0.0) {
            for (int64_t p = ptr[i]; p < ptr[i + 1]; ++p) {
                int32_t j = ids[p];
                if (!isDenseHub[j] && val[p] != 0.0) ++cnt;
            }
        }
        cPtr[i + 1] = cPtr[i] + cnt;
    }
    const int64_t cNnz = cPtr[n];
    std::vector<int32_t> cIds(static_cast<size_t>(cNnz));
    std::vector<double> cCost(static_cast<size_t>(cNnz));

    pool.ParallelFor(0, n, 4096, [&](int32_t lo, int32_t hi) {
        for (int32_t i = lo; i < hi; ++i) {
            if (isDenseHub[i] || eqRowMax[i] <= 0.0) continue;
            double si = preScale[i];
            double lrm = logRowMax[i];
            int64_t dst = cPtr[i];
            for (int64_t p = ptr[i]; p < ptr[i + 1]; ++p) {
                int32_t j = ids[p];
                double av = std::fabs(val[p]) * si * preScale[j];
                if (!isDenseHub[j] && av > 0.0) {
                    double w = lrm - std::log(av);
                    if (w < 0.0) w = 0.0;
                    cIds[dst] = j;
                    cCost[dst] = w;
                    ++dst;
                }
            }
        }
    });

    const double INF = 1e300;
    std::vector<double> u(static_cast<size_t>(n), INF);
    std::vector<double> v(static_cast<size_t>(n), INF);
    std::vector<int32_t> rowToCol(static_cast<size_t>(n), -1);
    std::vector<int32_t> colToRow(static_cast<size_t>(n), -1);

    // Step 2: Dual initialization u[i] = min_j c(i,j), v[j] = min_i (c(i,j) - u[i]).
    for (int32_t i = 0; i < n; ++i) {
        if (cPtr[i] == cPtr[i + 1]) {
            u[i] = 0.0;
            continue;
        }
        double mn = INF;
        for (int64_t p = cPtr[i]; p < cPtr[i + 1]; ++p) {
            if (cCost[p] < mn) mn = cCost[p];
        }
        u[i] = mn;
    }
    for (int32_t i = 0; i < n; ++i) {
        double ui = u[i];
        for (int64_t p = cPtr[i]; p < cPtr[i + 1]; ++p) {
            int32_t j = cIds[p];
            double rc = cCost[p] - ui;
            if (rc < v[j]) v[j] = rc;
        }
    }
    for (int32_t j = 0; j < n; ++j) {
        if (v[j] == INF) v[j] = 0.0;
    }

    // Step 3: Karp-Sipser degree-ordered greedy warm-start on tight edges (low-degree rows first!).
    std::vector<int32_t> ksOrder(static_cast<size_t>(n));
    {
        int32_t bCnt[32] = {0};
        auto dbkt = [&](int32_t i) -> int32_t {
            uint32_t d = static_cast<uint32_t>(cPtr[i + 1] - cPtr[i]);
            int32_t b = 0;
            while (d > 0 && b < 31) { d >>= 1; ++b; }
            return b;
        };
        for (int32_t i = 0; i < n; ++i) bCnt[dbkt(i)]++;
        int32_t bOff[32];
        int32_t acc = 0;
        for (int32_t b = 0; b < 32; ++b) { bOff[b] = acc; acc += bCnt[b]; }
        for (int32_t i = 0; i < n; ++i) ksOrder[bOff[dbkt(i)]++] = i;
    }

    constexpr double EPS_TIGHT = 1e-12;
    for (int32_t idx = 0; idx < n; ++idx) {
        int32_t i = ksOrder[idx];
        if (rowToCol[i] != -1) continue;
        int32_t bestTight = -1;
        for (int64_t p = cPtr[i]; p < cPtr[i + 1]; ++p) {
            int32_t j = cIds[p];
            if (colToRow[j] == -1 && (cCost[p] - u[i] - v[j]) <= EPS_TIGHT) {
                if (j == i) {
                    bestTight = j;
                    break;
                }
                if (bestTight == -1) bestTight = j;
            }
        }
        if (bestTight != -1) {
            rowToCol[i] = bestTight;
            colToRow[bestTight] = i;
        }
    }

    // 1-step augmenting path pass over tight edges
    for (int32_t idx = 0; idx < n; ++idx) {
        int32_t i = ksOrder[idx];
        if (rowToCol[i] != -1) continue;
        for (int64_t p = cPtr[i]; p < cPtr[i + 1]; ++p) {
            int32_t j = cIds[p];
            if ((cCost[p] - u[i] - v[j]) > EPS_TIGHT) continue;
            int32_t i2 = colToRow[j];
            if (i2 == -1) {
                rowToCol[i] = j;
                colToRow[j] = i;
                break;
            }
            bool augmented = false;
            for (int64_t q = cPtr[i2]; q < cPtr[i2 + 1]; ++q) {
                int32_t j2 = cIds[q];
                if (colToRow[j2] == -1 && (cCost[q] - u[i2] - v[j2]) <= EPS_TIGHT) {
                    rowToCol[i2] = j2;
                    colToRow[j2] = i2;
                    rowToCol[i] = j;
                    colToRow[j] = i;
                    augmented = true;
                    break;
                }
            }
            if (augmented) break;
        }
    }

    // Step 4: Dijkstra shortest augmenting path for remaining unmatched rows.
    detail::IndexedMinHeap heap(n);
    std::vector<int32_t> pr(static_cast<size_t>(n), -1);
    std::vector<int32_t> visitedCols;
    std::vector<int32_t> settledCols;
    std::vector<int32_t> settledStamp(static_cast<size_t>(n), 0);
    std::vector<uint8_t> deadCol(static_cast<size_t>(n), 0);
    int32_t curStamp = 0;
    visitedCols.reserve(1024);
    settledCols.reserve(1024);

    const int64_t totalEdgeBudget = std::min<int64_t>(
        400000000LL, std::max<int64_t>(80000000LL, 30LL * std::max<int64_t>(nnz, 1)));
    int64_t edgesRelaxed = 0;
    int32_t consecutiveFails = 0;

    for (int32_t root = 0; root < n; ++root) {
        if (rowToCol[root] != -1 || cPtr[root] == cPtr[root + 1]) continue;
        if (edgesRelaxed > totalEdgeBudget) break;

        ++curStamp;
        visitedCols.clear();
        settledCols.clear();

        double lsp = INF;
        int32_t jBest = -1;
        int32_t rootBestPred = -1;

        double uRoot = u[root];
        for (int64_t p = cPtr[root]; p < cPtr[root + 1]; ++p) {
            ++edgesRelaxed;
            int32_t j = cIds[p];
            if (deadCol[j]) continue;
            double d = cCost[p] - uRoot - v[j];
            if (d < 0.0) d = 0.0;
            if (d >= lsp) continue;
            if (colToRow[j] == -1) {
                lsp = d;
                jBest = j;
                rootBestPred = root;
                if (lsp <= EPS_TIGHT) break;
            } else {
                if (heap.pos[j] == 0) visitedCols.push_back(j);
                if (heap.pos[j] == 0 || d < heap.dist[j]) {
                    pr[j] = root;
                    heap.PushOrDecrease(j, d);
                }
            }
        }

        int64_t perRowLimit = (consecutiveFails > 6) ? 2048 : ((n > 2000000) ? 200000 : 2000000);
        int64_t rowSteps = 0;
        while (lsp > EPS_TIGHT && !heap.Empty() && heap.MinKey() < lsp && rowSteps < perRowLimit) {
            int32_t j = heap.PopMin();
            double dj = heap.dist[j];
            settledStamp[j] = curStamp;
            settledCols.push_back(j);
            int32_t i = colToRow[j];
            double ui = u[i];
            for (int64_t p = cPtr[i]; p < cPtr[i + 1]; ++p) {
                ++edgesRelaxed;
                ++rowSteps;
                int32_t j2 = cIds[p];
                if (deadCol[j2] || settledStamp[j2] == curStamp) continue;
                double d2 = dj + cCost[p] - ui - v[j2];
                if (d2 < dj) d2 = dj;
                if (d2 >= lsp) continue;
                if (colToRow[j2] == -1) {
                    lsp = d2;
                    jBest = j2;
                    rootBestPred = i;
                } else {
                    if (heap.pos[j2] == 0) visitedCols.push_back(j2);
                    if (heap.pos[j2] == 0 || d2 < heap.dist[j2]) {
                        pr[j2] = i;
                        heap.PushOrDecrease(j2, d2);
                    }
                }
            }
        }

        if (jBest != -1) {
            consecutiveFails = 0;
            // Exact Duff-Koster MC64 dual update MUST run BEFORE modifying colToRow during augmentation!
            for (int32_t sc : settledCols) {
                double delta = lsp - heap.dist[sc];
                v[sc] -= delta;
                int32_t sr = colToRow[sc];
                if (sr != -1) u[sr] += delta;
            }
            u[root] += lsp;

            int32_t j = jBest;
            int32_t i = rootBestPred;
            while (i != root) {
                int32_t jPrev = rowToCol[i];
                rowToCol[i] = j;
                colToRow[j] = i;
                j = jPrev;
                i = pr[j];
            }
            rowToCol[root] = j;
            colToRow[j] = root;
        } else {
            ++consecutiveFails;
            // Exact Hall-deficiency pruning: if Dijkstra exhausted the entire reachable set without finding
            // any unmatched column, NO column in settledCols can EVER reach a free column in future searches!
            if (rowSteps < perRowLimit && heap.Empty()) {
                for (int32_t sc : settledCols) deadCol[sc] = 1;
            }
        }

        heap.Clear(visitedCols);
    }

    // Step 5: Combine pre-Ruiz scaling with symmetric MC64 dual scaling, then cap dense-hub row norms!
    for (int32_t i = 0; i < n; ++i) {
        double logS = 0.0;
        if (!isDenseHub[i] && rowToCol[i] != -1 && colToRow[i] != -1 && eqRowMax[i] > 0.0) {
            logS = 0.5 * (u[i] + v[i] - logRowMax[i]);
        }
        if (!std::isfinite(logS)) logS = 0.0;
        if (logS < -40.0) logS = -40.0;
        if (logS > 40.0) logS = 40.0;
        double s = preScale[i] * std::exp(logS);
        if (!std::isfinite(s) || s <= 0.0) s = 1.0;
        if (s < 1e-18) s = 1e-18;
        if (s > 1e18) s = 1e18;
        res.scaleFactors[i] = s;
    }
    if (denseHubCnt > 0) {
        for (int32_t i = 0; i < n; ++i) {
            if (!isDenseHub[i]) continue;
            double rmax = 0.0;
            double si = res.scaleFactors[i];
            for (int64_t p = ptr[i]; p < ptr[i + 1]; ++p) {
                int32_t j = ids[p];
                if (isDenseHub[j]) continue;
                double v = std::fabs(val[p]) * si * res.scaleFactors[j];
                if (v > rmax) rmax = v;
            }
            if (rmax > 1.0 && std::isfinite(rmax)) {
                double ns = si / rmax;
                if (ns > 1e-18 && std::isfinite(ns)) res.scaleFactors[i] = ns;
            }
        }
    }

    auto getScaledAbs = [&](int32_t i, int32_t j) -> double {
        const int32_t* beg = ids + ptr[i];
        const int32_t* end = ids + ptr[i + 1];
        const int32_t* it = std::lower_bound(beg, end, j);
        if (it == end || *it != j) return 0.0;
        int64_t idx = (it - ids);
        return std::fabs(val[idx]) * res.scaleFactors[i] * res.scaleFactors[j];
    };

    // Step 6: Symmetric cycle decomposition into 1x1 and 2x2 pivots (Duff-Pralet).
    std::vector<uint8_t> visited(static_cast<size_t>(n), 0);
    std::vector<int32_t> cycle;
    cycle.reserve(256);

    auto tryPair = [&](int32_t a, int32_t b) {
        if (a == b || a < 0 || b < 0) return;
        if (isDenseHub[a] || isDenseHub[b]) return;
        double ab = getScaledAbs(a, b);
        if (ab < 1e-12) return;
        double da = getScaledAbs(a, a);
        double db = getScaledAbs(b, b);
        const double pairSkip = (zeroDiagCnt == 0) ? opts.ipmPairSkipDiag : 0.25;
        if (da >= pairSkip && db >= pairSkip) return;
        res.partner[a] = b;
        res.partner[b] = a;
        ++res.num2x2Pairs;
    };

    for (int32_t start = 0; start < n; ++start) {
        if (visited[start] || rowToCol[start] == -1) continue;
        cycle.clear();
        int32_t cur = start;
        while (cur != -1 && !visited[cur]) {
            visited[cur] = 1;
            cycle.push_back(cur);
            cur = rowToCol[cur];
        }
        const int32_t len = static_cast<int32_t>(cycle.size());
        if (len <= 1) continue;
        if (len == 2) {
            tryPair(cycle[0], cycle[1]);
        } else if (cur == start) {
            if ((len & 1) == 0) {
                double min0 = INF, min1 = INF;
                double sum0 = 0.0, sum1 = 0.0;
                for (int32_t k = 0; k < len; k += 2) {
                    double w0 = getScaledAbs(cycle[k], cycle[k + 1]);
                    double w1 = getScaledAbs(cycle[k + 1], cycle[(k + 2) % len]);
                    min0 = std::min(min0, w0);
                    min1 = std::min(min1, w1);
                    sum0 += w0;
                    sum1 += w1;
                }
                int32_t offset = (min1 > min0 || (min1 == min0 && sum1 > sum0)) ? 1 : 0;
                for (int32_t k = 0; k < len; k += 2) {
                    tryPair(cycle[(k + offset) % len], cycle[(k + offset + 1) % len]);
                }
            } else {
                int32_t bestSingle = 0;
                double bestDiag = -1.0;
                for (int32_t k = 0; k < len; ++k) {
                    double dk = getScaledAbs(cycle[k], cycle[k]);
                    if (dk > bestDiag) {
                        bestDiag = dk;
                        bestSingle = k;
                    }
                }
                for (int32_t k = 1; k < len; k += 2) {
                    tryPair(cycle[(bestSingle + k) % len], cycle[(bestSingle + k + 1) % len]);
                }
            }
        } else {
            for (int32_t k = 0; k + 1 < len; k += 2) {
                tryPair(cycle[k], cycle[k + 1]);
            }
        }
    }

    // Step 7: Rescue any remaining unpaired zero/tiny-diagonal rows (e.g. from odd cycles) by pairing
    // with the strongest available 1x1 neighbor (preferring lower degree on ties).
    const double rescueThresh = (zeroDiagCnt == 0) ? opts.ipmPairSkipDiag : 1e-6;
    for (int32_t i = 0; i < n; ++i) {
        if (res.partner[i] != i || isDenseHub[i]) continue;
        if (diagAbs[i] != 0.0 && getScaledAbs(i, i) >= rescueThresh) continue;
        int32_t bestJ = -1;
        double bestW = 1e-6;
        int32_t bestDeg = std::numeric_limits<int32_t>::max();
        for (int64_t p = ptr[i]; p < ptr[i + 1]; ++p) {
            int32_t j = ids[p];
            if (j == i || isDenseHub[j] || res.partner[j] != j) continue;
            double w = std::fabs(val[p]) * res.scaleFactors[i] * res.scaleFactors[j];
            if (w > bestW * 1.01 || (w >= bestW * 0.99 && deg[j] < bestDeg)) {
                bestW = w;
                bestDeg = deg[j];
                bestJ = j;
            }
        }
        if (bestJ != -1) {
            res.partner[i] = bestJ;
            res.partner[bestJ] = i;
            ++res.num2x2Pairs;
        }
    }

    return res;
}

}  // namespace ncs_ext_smo

#endif  // NCS_EXT_SMO_MATCHING_HPP
