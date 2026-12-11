/*
 * Standalone unit test & ABI contract verifier for external LDL^T SMO core.
 * Covers edge cases (n=0, n=1, n=2 indefinite, disconnected/isolated, pure deg-2 cycles,
 * dense arrowheads, saddle-point zero-diag 3D grids, invalid ABI inputs, determinism).
 */

#include "NcsLdlSmoExport.h"
#include "smo_driver.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

static void ValidateResultStrict(const NcsLdlSmoInput& in, const NcsLdlSmoResult* res) {
    assert(res != nullptr);
    assert(res->_mem == static_cast<const void*>(res));
    assert(res->magic == NCS_LDL_SMO_MAGIC);
    assert(res->version == NCS_LDL_SMO_VERSION);
    assert(res->n == in.n);
    const int32_t n = in.n;

    size_t off = ncs_ext_smo::AlignUp8(sizeof(NcsLdlSmoResult));
    off = ncs_ext_smo::AlignUp8(off + static_cast<size_t>(n) * sizeof(int32_t));
    off = ncs_ext_smo::AlignUp8(off + static_cast<size_t>(n) * sizeof(int32_t));
    off = ncs_ext_smo::AlignUp8(off + static_cast<size_t>(n) * sizeof(double));
    off = ncs_ext_smo::AlignUp8(off + static_cast<size_t>(n + 1) * sizeof(int64_t));
    off = ncs_ext_smo::AlignUp8(off + static_cast<size_t>(res->patternNnz) * sizeof(int32_t));
    assert(res->_memBytes >= off);

    // 1. Bijection check on perm
    std::vector<int32_t> invPerm(static_cast<size_t>(n), -1);
    for (int32_t k = 0; k < n; ++k) {
        int32_t oldU = res->perm[k];
        assert(oldU >= 0 && oldU < n);
        assert(invPerm[oldU] == -1);
        invPerm[oldU] = k;
    }

    // 2. Scale factors check
    for (int32_t i = 0; i < n; ++i) {
        assert(std::isfinite(res->scaleFactors[i]) && res->scaleFactors[i] > 0.0);
    }

    // 3. Pattern CSR check: monotone ptr, strictly ascending ids, strict symmetry, superset of P*A*P^T
    assert(res->patternPtr[0] == 0);
    assert(res->patternPtr[n] == res->patternNnz);
    for (int32_t i = 0; i < n; ++i) {
        assert(res->patternPtr[i] <= res->patternPtr[i + 1]);
        int32_t prev = -1;
        for (int64_t p = res->patternPtr[i]; p < res->patternPtr[i + 1]; ++p) {
            int32_t j = res->patternIds[p];
            assert(j >= 0 && j < n);
            assert(j > prev);
            prev = j;
            // Symmetry check
            const int32_t* beg = res->patternIds + res->patternPtr[j];
            const int32_t* end = res->patternIds + res->patternPtr[j + 1];
            assert(std::binary_search(beg, end, i));
        }
    }
    for (int32_t oldI = 0; oldI < n; ++oldI) {
        int32_t newI = invPerm[oldI];
        const int32_t* beg = res->patternIds + res->patternPtr[newI];
        const int32_t* end = res->patternIds + res->patternPtr[newI + 1];
        for (int64_t p = in.ptr[oldI]; p < in.ptr[oldI + 1]; ++p) {
            int32_t newJ = invPerm[in.ids[p]];
            assert(std::binary_search(beg, end, newJ));
        }
    }

    // 4. Parent check: exact etree AND strict DFS post-order (contiguous subtrees)!
    std::vector<int32_t> trueParent(static_cast<size_t>(n), n);
    std::vector<int32_t> anc(static_cast<size_t>(n), -1);
    for (int32_t k = 0; k < n; ++k) {
        for (int64_t p = res->patternPtr[k]; p < res->patternPtr[k + 1]; ++p) {
            int32_t i = res->patternIds[p];
            if (i >= k) break;
            int32_t r = i;
            while (r != -1 && r < k) {
                int32_t nxt = anc[r];
                anc[r] = k;
                if (nxt == -1) { trueParent[r] = k; break; }
                r = nxt;
            }
        }
    }
    std::vector<int32_t> subSz(static_cast<size_t>(n), 1);
    std::vector<int32_t> minDesc(static_cast<size_t>(n));
    for (int32_t i = 0; i < n; ++i) {
        assert(res->parent[i] > i && res->parent[i] <= n);
        assert(res->parent[i] == trueParent[i]);
        minDesc[i] = i;
    }
    for (int32_t i = 0; i < n; ++i) {
        int32_t p = res->parent[i];
        if (p < n) {
            subSz[p] += subSz[i];
            if (minDesc[i] < minDesc[p]) minDesc[p] = minDesc[i];
        }
    }
    // Strict DFS post-order invariant: every subtree rooted at i spans EXACTLY [i - subSz[i] + 1 .. i]
    for (int32_t i = 0; i < n; ++i) {
        assert(minDesc[i] == i - subSz[i] + 1);
    }
}

struct TestMatrix {
    int32_t n = 0;
    std::vector<int64_t> ptr;
    std::vector<int32_t> ids;
    std::vector<double> val;

    NcsLdlSmoInput View() const {
        NcsLdlSmoInput in{};
        in.magic = NCS_LDL_SMO_MAGIC;
        in.version = NCS_LDL_SMO_VERSION;
        in.scalarType = NCS_LDL_SMO_SCALAR_REAL_DOUBLE;
        in.n = n;
        in.nnz = static_cast<int64_t>(ids.size());
        in.ptr = ptr.data();
        in.ids = ids.data();
        in.val = val.data();
        return in;
    }
};

static TestMatrix BuildFromEdges(int32_t n, const std::vector<std::tuple<int32_t, int32_t, double>>& entries) {
    std::vector<std::vector<std::pair<int32_t, double>>> rows(static_cast<size_t>(n));
    for (const auto& t : entries) {
        int32_t r = std::get<0>(t), c = std::get<1>(t);
        double v = std::get<2>(t);
        rows[r].push_back({c, v});
        if (r != c) rows[c].push_back({r, v});
    }
    TestMatrix tm;
    tm.n = n;
    tm.ptr.assign(static_cast<size_t>(n + 1), 0);
    for (int32_t i = 0; i < n; ++i) {
        std::sort(rows[i].begin(), rows[i].end());
        for (size_t k = 0; k < rows[i].size(); ++k) {
            if (k > 0 && rows[i][k].first == rows[i][k - 1].first) {
                tm.val.back() += rows[i][k].second;
            } else {
                tm.ids.push_back(rows[i][k].first);
                tm.val.push_back(rows[i][k].second);
            }
        }
        tm.ptr[i + 1] = static_cast<int64_t>(tm.ids.size());
    }
    return tm;
}

static void RunAndVerify(const char* label, const TestMatrix& tm, int32_t threads) {
    NcsLdlSmoInput in = tm.View();
    NcsLdlSmoContext ctx{};
    ctx.numThreads = threads;
    ctx.orderType = NCS_LDL_SMO_ORDER_SCOTCH;
    ctx.deterministic = 1;

    NcsLdlSmoResult* r1 = nullptr;
    NcsLdlSmoResult* r2 = nullptr;
    int rc1 = ncs_ext_smo::RunExternalSmo(&in, &r1, &ctx);
    assert(rc1 == NCS_LDL_RETCODE_SUCCESS);
    ValidateResultStrict(in, r1);

    int rc2 = ncs_ext_smo::RunExternalSmo(&in, &r2, &ctx);
    assert(rc2 == NCS_LDL_RETCODE_SUCCESS);
    ValidateResultStrict(in, r2);

    // Deterministic bit-exact check
    assert(r1->patternNnz == r2->patternNnz);
    if (tm.n > 0) {
        assert(std::memcmp(r1->perm, r2->perm, static_cast<size_t>(tm.n) * sizeof(int32_t)) == 0);
        assert(std::memcmp(r1->parent, r2->parent, static_cast<size_t>(tm.n) * sizeof(int32_t)) == 0);
        assert(std::memcmp(r1->scaleFactors, r2->scaleFactors, static_cast<size_t>(tm.n) * sizeof(double)) == 0);
    }
    assert(std::memcmp(r1->patternPtr, r2->patternPtr, static_cast<size_t>(tm.n + 1) * sizeof(int64_t)) == 0);
    if (r1->patternNnz > 0) {
        assert(std::memcmp(r1->patternIds, r2->patternIds, static_cast<size_t>(r1->patternNnz) * sizeof(int32_t)) == 0);
    }

    // Also verify zero-copy RunSmoCore produces bit-exact identical arrays + exact invPerm!
    ncs_ext_smo::SmoInputView view{in.n, in.nnz, in.ptr, in.ids, in.val};
    ncs_ext_smo::SmoOptions opts{};
    opts.numThreads = threads;
    opts.deterministic = true;
    ncs_ext_smo::SmoCoreResult core;
    int rcCore = ncs_ext_smo::RunSmoCore(view, opts, core);
    assert(rcCore == NCS_LDL_RETCODE_SUCCESS);
    assert(core.n == tm.n);
    assert(static_cast<int32_t>(core.perm.size()) == tm.n);
    assert(static_cast<int32_t>(core.invPerm.size()) == tm.n);
    assert(static_cast<int64_t>(core.patternIds.size()) == r1->patternNnz);
    for (int32_t k = 0; k < tm.n; ++k) {
        assert(core.perm[k] == r1->perm[k]);
        assert(core.invPerm[core.perm[k]] == k);
        assert(core.parent[k] == r1->parent[k]);
        assert(core.scaleFactors[k] == r1->scaleFactors[k]);
    }

    std::free(r1);
    std::free(r2);
    std::printf("[PASS] %-30s (n=%d, nnz=%lld, threads=%d)\n", label, tm.n, (long long)in.nnz, threads);
}

int main() {
    // 1. Contract rejection tests
    {
        NcsLdlSmoInput bad{};
        bad.magic = 0x12345678u;
        bad.version = NCS_LDL_SMO_VERSION;
        bad.scalarType = NCS_LDL_SMO_SCALAR_REAL_DOUBLE;
        NcsLdlSmoContext ctx{};
        NcsLdlSmoResult* out = reinterpret_cast<NcsLdlSmoResult*>(0x1);
        assert(ncs_ext_smo::RunExternalSmo(&bad, &out, &ctx) == NCS_LDL_RETCODE_NOT_IMPLEMENTED);
        assert(out == nullptr);

        bad.magic = NCS_LDL_SMO_MAGIC;
        bad.version = 99u;
        out = reinterpret_cast<NcsLdlSmoResult*>(0x1);
        assert(ncs_ext_smo::RunExternalSmo(&bad, &out, &ctx) == NCS_LDL_RETCODE_NOT_IMPLEMENTED);
        assert(out == nullptr);

        bad.version = NCS_LDL_SMO_VERSION;
        bad.scalarType = NCS_LDL_SMO_SCALAR_COMPLEX_DOUBLE;
        out = reinterpret_cast<NcsLdlSmoResult*>(0x1);
        assert(ncs_ext_smo::RunExternalSmo(&bad, &out, &ctx) == NCS_LDL_RETCODE_NOT_IMPLEMENTED);
        assert(out == nullptr);
        std::printf("[PASS] ABI error/opt-out rejection\n");
    }

    // 2. Tiny matrices
    RunAndVerify("n=0 empty", BuildFromEdges(0, {}), 1);
    RunAndVerify("n=1 single diag", BuildFromEdges(1, {{0, 0, 5.0}}), 1);
    RunAndVerify("n=2 zero-diag 2x2", BuildFromEdges(2, {{0, 1, 3.0}}), 1);

    // 3. Disconnected + isolated + pure degree-2 cycle
    {
        std::vector<std::tuple<int32_t, int32_t, double>> e;
        e.push_back({0, 0, 1.0});  // isolated
        e.push_back({1, 1, 2.0});  // isolated
        // Pure deg-2 cycle on 2..101
        for (int i = 0; i < 100; ++i) {
            e.push_back({2 + i, 2 + i, 4.0});
            e.push_back({2 + i, 2 + ((i + 1) % 100), -1.0});
        }
        // Star/tree on 102..150
        for (int i = 103; i <= 150; ++i) {
            e.push_back({i, i, 2.0});
            e.push_back({102, i, -0.5});
        }
        e.push_back({102, 102, 30.0});
        RunAndVerify("disconnected+cycle+star", BuildFromEdges(151, e), 4);
    }

    // 4. Dense arrowhead with zero-diag dense rows (boyd1 pattern)
    {
        int32_t n = 600;
        std::vector<std::tuple<int32_t, int32_t, double>> e;
        for (int i = 0; i < 595; ++i) {
            e.push_back({i, i, 10.0 + (i % 7)});
            if (i + 1 < 595) e.push_back({i, i + 1, -1.0});
            if (i + 25 < 595) e.push_back({i, i + 25, -0.5});
            for (int h = 595; h < 600; ++h) {
                e.push_back({i, h, 0.01 * ((i + h) % 5 + 1)});
            }
        }
        RunAndVerify("arrowhead_zero_diag_hubs", BuildFromEdges(n, e), 4);
    }

    // 5. 3D KKT saddle-point grid (primal + zero-diag dual -> MC64 + 2x2 completion + ND + postorder)
    {
        int32_t L = 10;
        int32_t nP = L * L * L;  // 1000 primal
        int32_t nD = nP;         // 1000 dual (zero diagonal!)
        std::vector<std::tuple<int32_t, int32_t, double>> e;
        auto id = [&](int x, int y, int z) { return (x * L + y) * L + z; };
        for (int x = 0; x < L; ++x)
            for (int y = 0; y < L; ++y)
                for (int z = 0; z < L; ++z) {
                    int u = id(x, y, z);
                    e.push_back({u, u, 6.0});
                    if (x + 1 < L) e.push_back({u, id(x + 1, y, z), -1.0});
                    if (y + 1 < L) e.push_back({u, id(x, y + 1, z), -1.0});
                    if (z + 1 < L) e.push_back({u, id(x, y, z + 1), -1.0});
                    // Dual variable nP + u couples to u and one neighbor
                    e.push_back({u, nP + u, 2.0});
                    if (x + 1 < L) e.push_back({id(x + 1, y, z), nP + u, 0.5});
                }
        RunAndVerify("3d_kkt_saddle_2000", BuildFromEdges(nP + nD, e), 8);
    }

    // 6. Multi-DOF 3D FEM twin-block grid (4 DOFs/node -> 4x twin compression!)
    {
        int32_t L = 8, dof = 4;
        int32_t nNodes = L * L * L;
        std::vector<std::tuple<int32_t, int32_t, double>> e;
        auto id = [&](int x, int y, int z) { return (x * L + y) * L + z; };
        auto addBlock = [&](int u, int v, double w) {
            for (int a = 0; a < dof; ++a)
                for (int b = 0; b < dof; ++b) {
                    int r = u * dof + a, c = v * dof + b;
                    if (r <= c) e.push_back({r, c, (r == c) ? 10.0 : w});
                }
        };
        for (int x = 0; x < L; ++x)
            for (int y = 0; y < L; ++y)
                for (int z = 0; z < L; ++z) {
                    int u = id(x, y, z);
                    addBlock(u, u, 1.0);
                    if (x + 1 < L) addBlock(u, id(x + 1, y, z), -0.2);
                    if (y + 1 < L) addBlock(u, id(x, y + 1, z), -0.2);
                    if (z + 1 < L) addBlock(u, id(x, y, z + 1), -0.2);
                }
        RunAndVerify("3d_fem_4dof_twins_2048", BuildFromEdges(nNodes * dof, e), 8);
    }

    // 7. TSOPF-like ZZ zero-zero KKT saddle-point + dense linking hubs (tests Pre-Ruiz + ZZ Low-to-High lift)
    {
        int32_t nBase = 400;
        int32_t nHubs = 6;
        int32_t n = nBase * 2 + nHubs;
        std::vector<std::tuple<int32_t, int32_t, double>> e;
        // Pure zero-diagonal coupled pairs (i, nBase + i) + local grid + dense hubs
        for (int i = 0; i < nBase; ++i) {
            e.push_back({i, nBase + i, 5.0 * ((i % 5) + 1)});
            if (i + 1 < nBase) {
                e.push_back({i, i + 1, 1.0});
                e.push_back({i, nBase + i + 1, 0.25});
            }
            if (i + 20 < nBase) e.push_back({nBase + i, nBase + i + 20, 0.5});
            for (int h = 0; h < nHubs; ++h) {
                e.push_back({i, nBase * 2 + h, 1e3 * ((h + 1) * 0.1)});
            }
        }
        RunAndVerify("zz_kkt_dense_hubs_806", BuildFromEdges(n, e), 8);
    }

    // 8. Barrier-regularized IPM KKT with 1-to-1 degree-1 bound slacks (c-73 / c-big pattern)
    {
        int32_t L = 24;
        int32_t nCore = L * L;  // 576 core nodes
        int32_t n = nCore * 2;  // 576 core + 576 degree-1 slacks
        std::vector<std::tuple<int32_t, int32_t, double>> e;
        auto id = [&](int x, int y) { return x * L + y; };
        for (int x = 0; x < L; ++x)
            for (int y = 0; y < L; ++y) {
                int u = id(x, y);
                // Primal barrier diag ~ 1e4, weak dual-regularization slack diag ~ -1e-6
                e.push_back({u, u, 1e4});
                e.push_back({nCore + u, nCore + u, -1e-6});
                e.push_back({u, nCore + u, 1.0});
                if (x + 1 < L) e.push_back({u, id(x + 1, y), -2.0});
                if (y + 1 < L) e.push_back({u, id(x, y + 1), -2.0});
            }
        RunAndVerify("ipm_kkt_deg1_slacks_1152", BuildFromEdges(n, e), 8);
    }

    std::printf("[ALL SMO UNIT TESTS PASSED]\n");
    return 0;
}
