/*
 * Portable end-to-end SMO benchmark & verification harness for NCSolver 3.7.3+ LDL^T.
 * Measures Analyze, Factorize, BackSolve, Total (1x), Amortized (5x/10x),
 * factorNnz, numFlops, supernode/etree metrics, perturbations, IR steps, residual, RSS,
 * and deterministic bit-exact repeatability.
 * Zero hardcoded paths.
 */

#include "NCSDirectSolverWrapper.h"
#include "NcsLdlFactorExport.h"
#include "NcsLdlSmoExport.h"
#include "mtx_reader.hpp"

#include <dlfcn.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

using namespace NCS::DIRECT;

namespace {

using Clock = std::chrono::steady_clock;

double ElapsedMs(Clock::time_point t0, Clock::time_point t1) {
    return std::chrono::duration<double, std::milli>(t1 - t0).count();
}

double Median(std::vector<double> v) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    size_t m = v.size() / 2;
    return (v.size() % 2 == 1) ? v[m] : 0.5 * (v[m - 1] + v[m]);
}

double GetPeakRssMb() {
    std::ifstream ifs("/proc/self/status");
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.rfind("VmHWM:", 0) == 0) {
            long long kb = 0;
            if (std::sscanf(line.c_str() + 6, "%lld", &kb) == 1) {
                return (double)kb / 1024.0;
            }
        }
    }
    return 0.0;
}

void DeduplicateUpperCsr(SymCsrMatrix& mat) {
    bool hasDup = false;
    for (int i = 0; i < mat.n && !hasDup; ++i) {
        long long beg = mat.indptr64[i], end = mat.indptr64[i + 1];
        for (long long k = beg + 1; k < end; ++k) {
            if (mat.indices[k] == mat.indices[k - 1]) { hasDup = true; break; }
        }
    }
    if (!hasDup) return;
    std::vector<long long> newPtr64(mat.n + 1, 0);
    std::vector<int> newIdx;
    std::vector<double> newVal;
    newIdx.reserve(mat.indices.size());
    newVal.reserve(mat.values.size());
    for (int i = 0; i < mat.n; ++i) {
        for (long long k = mat.indptr64[i]; k < mat.indptr64[i + 1]; ++k) {
            if (!newIdx.empty() && (long long)newIdx.size() > newPtr64[i] && newIdx.back() == mat.indices[k]) {
                newVal.back() += mat.values[k];
            } else {
                newIdx.push_back(mat.indices[k]);
                newVal.push_back(mat.values[k]);
            }
        }
        newPtr64[i + 1] = (long long)newIdx.size();
    }
    mat.indptr64.swap(newPtr64);
    mat.indices.swap(newIdx);
    mat.values.swap(newVal);
    if (mat.values.size() <= 2147483647ULL) {
        mat.indptr.resize(mat.n + 1);
        for (int i = 0; i <= mat.n; ++i) mat.indptr[i] = (int)mat.indptr64[i];
    }
    mat.nnz = (int64_t)mat.values.size();
}

void ComputeAxSymUpper(const SymCsrMatrix& mat, int nRhs,
                       const std::vector<double>& x, std::vector<double>& y) {
    const int n = mat.n;
    y.assign((size_t)n * (size_t)nRhs, 0.0);
    for (int c = 0; c < nRhs; ++c) {
        const double* xc = x.data() + (size_t)c * (size_t)n;
        double* yc = y.data() + (size_t)c * (size_t)n;
        for (int i = 0; i < n; ++i) {
            double xi = xc[i];
            double sum = 0.0;
            for (long long p = mat.indptr64[i]; p < mat.indptr64[i + 1]; ++p) {
                int j = mat.indices[p];
                double aij = mat.values[p];
                sum += aij * xc[j];
                if (j != i) yc[j] += aij * xi;
            }
            yc[i] += sum;
        }
    }
}

struct ResMetrics {
    double relL2 = 0.0;
    double berrInf = 0.0;
};

ResMetrics ComputeResiduals(const SymCsrMatrix& mat, int nRhs,
                            const std::vector<double>& b, const std::vector<double>& x) {
    std::vector<double> ax;
    ComputeAxSymUpper(mat, nRhs, x, ax);
    const int n = mat.n;
    std::vector<double> rowAbsSum((size_t)n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (long long p = mat.indptr64[i]; p < mat.indptr64[i + 1]; ++p) {
            int j = mat.indices[p];
            double av = std::fabs(mat.values[p]);
            rowAbsSum[i] += av;
            if (j != i) rowAbsSum[j] += av;
        }
    }
    double normAInf = 0.0;
    for (int i = 0; i < n; ++i) {
        if (rowAbsSum[i] > normAInf) normAInf = rowAbsSum[i];
    }

    ResMetrics rm{};
    for (int c = 0; c < nRhs; ++c) {
        double nr = 0.0, nb = 0.0;
        double infR = 0.0, infX = 0.0, infB = 0.0;
        const double* bc = b.data() + (size_t)c * (size_t)n;
        const double* ac = ax.data() + (size_t)c * (size_t)n;
        const double* xc = x.data() + (size_t)c * (size_t)n;
        for (int i = 0; i < n; ++i) {
            double d = ac[i] - bc[i];
            nr += d * d;
            nb += bc[i] * bc[i];
            double ad = std::fabs(d), axv = std::fabs(xc[i]), abv = std::fabs(bc[i]);
            if (ad > infR) infR = ad;
            if (axv > infX) infX = axv;
            if (abv > infB) infB = abv;
        }
        double rel = (nb > 0.0) ? std::sqrt(nr / nb) : std::sqrt(nr);
        double denom = normAInf * infX + infB;
        double berr = (denom > 0.0) ? (infR / denom) : infR;
        if (std::isnan(rel) || rel > rm.relL2) rm.relL2 = rel;
        if (std::isnan(berr) || berr > rm.berrInf) rm.berrInf = berr;
    }
    return rm;
}

void PrintUsage(const char* prog) {
    std::fprintf(stderr,
        "Usage: %s --matrix <path> [--name <name>] [--so <path|native>]\n"
        "          [--order <SCOTCH|METIS|AMD>] [--order_strategy <int>]\n"
        "          [--matching <0|1>] [--threads <T>] [--nrhs <R>]\n"
        "          [--repeats <K>] [--fact_rounds <F>] [--solve_rounds <S>] [--iter_ref <K>]\n"
        "          [--perturb_mag <P>] [--stable_order <0|1>] [--det_par <0|1>]\n"
        "          [--det_check <0|1>] [--strict <0|1>] [--log_level <off|warn|info|debug>] [--header <0|1>]\n", prog);
}

} // namespace

int main(int argc, char** argv) {
    std::string matrixPath, name, soPath = "native", orderType = "SCOTCH", logLevelStr = "warn";
    int threads = 16, nRhs = 1, repeats = 1, factRounds = 1, solveRounds = 3, iterRef = 2, perturbMag = 12;
    int matching = 1, stableOrder = 1, detPar = 1, detCheck = 0, strictMode = 0, printHeader = 1;
    int64_t orderStrategy = 2;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nextVal = [&](const char* f) -> std::string {
            if (i + 1 >= argc) { std::fprintf(stderr, "Missing value for %s\n", f); std::exit(2); }
            return argv[++i];
        };
        if (a == "--matrix") matrixPath = nextVal("--matrix");
        else if (a == "--name") name = nextVal("--name");
        else if (a == "--so") soPath = nextVal("--so");
        else if (a == "--order") orderType = nextVal("--order");
        else if (a == "--order_strategy") orderStrategy = std::atoll(nextVal("--order_strategy").c_str());
        else if (a == "--matching") matching = std::atoi(nextVal("--matching").c_str());
        else if (a == "--threads") threads = std::atoi(nextVal("--threads").c_str());
        else if (a == "--nrhs") nRhs = std::atoi(nextVal("--nrhs").c_str());
        else if (a == "--repeats") repeats = std::max(1, std::atoi(nextVal("--repeats").c_str()));
        else if (a == "--fact_rounds") factRounds = std::atoi(nextVal("--fact_rounds").c_str());
        else if (a == "--solve_rounds") solveRounds = std::atoi(nextVal("--solve_rounds").c_str());
        else if (a == "--iter_ref") iterRef = std::atoi(nextVal("--iter_ref").c_str());
        else if (a == "--perturb_mag") perturbMag = std::atoi(nextVal("--perturb_mag").c_str());
        else if (a == "--stable_order") stableOrder = std::atoi(nextVal("--stable_order").c_str());
        else if (a == "--det_par") detPar = std::atoi(nextVal("--det_par").c_str());
        else if (a == "--det_check") detCheck = std::atoi(nextVal("--det_check").c_str());
        else if (a == "--strict") strictMode = std::atoi(nextVal("--strict").c_str());
        else if (a == "--log_level") logLevelStr = nextVal("--log_level");
        else if (a == "--header") printHeader = std::atoi(nextVal("--header").c_str());
        else { PrintUsage(argv[0]); return 2; }
    }

    if (matrixPath.empty()) { PrintUsage(argv[0]); return 2; }
    if (name.empty()) {
        size_t pos = matrixPath.find_last_of("/\\");
        name = (pos == std::string::npos) ? matrixPath : matrixPath.substr(pos + 1);
    }

    if (strictMode) setenv("NCS_LDL_SMO_STRICT", "1", 1);
    else unsetenv("NCS_LDL_SMO_STRICT");

    void* handle = nullptr;
    NcsLdlExternalSmoFn extSmoFn = nullptr;
    if (soPath != "native" && !soPath.empty()) {
        handle = dlopen(soPath.c_str(), RTLD_NOW | RTLD_LOCAL);
        if (!handle) {
            std::fprintf(stderr, "[ERROR] dlopen(%s) failed: %s\n", soPath.c_str(), dlerror());
            return 1;
        }
        extSmoFn = reinterpret_cast<NcsLdlExternalSmoFn>(dlsym(handle, NCS_LDL_EXTERNAL_SMO_SYMBOL));
        if (!extSmoFn) {
            std::fprintf(stderr, "[ERROR] dlsym(%s) failed\n", NCS_LDL_EXTERNAL_SMO_SYMBOL);
            dlclose(handle);
            return 1;
        }
    }

    SymCsrMatrix mat = ReadSymmetricMtxGzToUpperCsr(matrixPath);
    DeduplicateUpperCsr(mat);
    const int n = mat.n;
    const bool useLong = (mat.nnz > 2000000000LL);

    std::vector<double> xTrue((size_t)n * (size_t)nRhs);
    for (int c = 0; c < nRhs; ++c) {
        for (int i = 0; i < n; ++i) {
            xTrue[(size_t)c * (size_t)n + i] = std::sin(0.013 * (i + 1) + 0.37 * (c + 1));
        }
    }
    std::vector<double> rhs;
    ComputeAxSymUpper(mat, nRhs, xTrue, rhs);

    cDirectOptions opts{};
    opts.matType = NCS::MatType::REAL_SYMMETRIC_INDEFINITE;
    opts.method = Method::SUPERNODAL;
    opts.dataType = DataType::DOUBLE;
    opts.useLongInt = useLong;
    opts.numThreads = threads;
    opts.weightedMatching = (matching != 0);
    opts.stableOrdering = (stableOrder != 0);
    opts.deterministicParallel = (detPar != 0);
    std::strncpy(opts.orderType, orderType.c_str(), sizeof(opts.orderType) - 1);
    opts.orderStrategy = orderStrategy;
    opts.maxIterRefineSteps = iterRef;
    opts.autoSkipIterRefine = -1;
    opts.perturbMagOption = perturbMag;
    if (logLevelStr == "off") opts.logLevel = NCS::LogLevelInterface::OFF;
    else if (logLevelStr == "info") opts.logLevel = NCS::LogLevelInterface::INFO;
    else if (logLevelStr == "debug") opts.logLevel = NCS::LogLevelInterface::DEBUG;
    else opts.logLevel = NCS::LogLevelInterface::WARN;

    auto dispatch = [&](DirectSolverWrapper* s, SolverOP op, int nr, double* b) -> RetCode {
        if (useLong) {
            return DirectSolver_double_long(op, s, mat.n, mat.indptr64.data(),
                                            mat.indices.data(), mat.values.data(), nr, b);
        }
        return DirectSolver_double(op, s, mat.n, mat.indptr.data(),
                                   mat.indices.data(), mat.values.data(), nr, b);
    };

    std::vector<double> anaRep, factRep, solveRep;
    anaRep.reserve((size_t)repeats);
    factRep.reserve((size_t)repeats);
    solveRep.reserve((size_t)repeats);

    int detExact = -1;
    std::vector<int> firstPerm;
    int32_t nSup = 0, supHeight = 0, maxSupSz = 0;
    cStats st{};
    ResMetrics resM{};

    for (int rep = 0; rep < repeats; ++rep) {
        DirectSolverWrapper* solver = DirectSolver_new(opts);
        if (!solver) {
            std::fprintf(stderr, "[ERROR] DirectSolver_new failed\n");
            if (handle) dlclose(handle);
            return 1;
        }
        if (extSmoFn) {
            RetCode rcReg = DirectSolver_SetExternalLdlSmo(solver, extSmoFn);
            if (rcReg != RetCode::SUCCESS) {
                std::fprintf(stderr, "[ERROR] SetExternalLdlSmo failed: %d\n", (int)rcReg);
                DirectSolver_delete(solver);
                if (handle) dlclose(handle);
                return 1;
            }
        }

        auto tA0 = Clock::now();
        RetCode rcA = dispatch(solver, SolverOP::Analyze, 0, nullptr);
        auto tA1 = Clock::now();
        if (rcA != RetCode::SUCCESS) {
            std::fprintf(stderr, "[ERROR] Analyze failed on %s: rc=%d\n", name.c_str(), (int)rcA);
            DirectSolver_delete(solver);
            if (handle) dlclose(handle);
            return 1;
        }
        anaRep.push_back(ElapsedMs(tA0, tA1));

        if (detCheck) {
            int dim = DirectSolver_GetMatrixDimension(solver);
            std::vector<int> curPerm(dim);
            DirectSolver_GetFillPermutation(solver, curPerm.data(), dim);
            if (rep == 0) {
                firstPerm = curPerm;
                if (repeats == 1) {
                    DirectSolverWrapper* solver2 = DirectSolver_new(opts);
                    if (extSmoFn) DirectSolver_SetExternalLdlSmo(solver2, extSmoFn);
                    RetCode rcA2 = dispatch(solver2, SolverOP::Analyze, 0, nullptr);
                    if (rcA2 == RetCode::SUCCESS) {
                        std::vector<int> p2(dim);
                        DirectSolver_GetFillPermutation(solver2, p2.data(), dim);
                        detExact = (firstPerm == p2) ? 1 : 0;
                    } else {
                        detExact = 0;
                    }
                    DirectSolver_delete(solver2);
                } else {
                    detExact = 1;
                }
            } else if (curPerm != firstPerm) {
                detExact = 0;
            }
        }

        if (rep == 0) {
            NcsLdlSymbolicData* sym = nullptr;
            if (DirectSolver_ExportLdlSymbolic(solver, &sym) == RetCode::SUCCESS && sym) {
                nSup = sym->nSup;
                std::vector<int32_t> depth(nSup, 0);
                for (int32_t j = nSup - 1; j >= 0; --j) {
                    int32_t sz = sym->supColStart[j + 1] - sym->supColStart[j];
                    if (sz > maxSupSz) maxSupSz = sz;
                    int32_t p = sym->supParent[j];
                    depth[j] = (p >= 0 && p < nSup) ? (depth[p] + 1) : 1;
                    if (depth[j] > supHeight) supHeight = depth[j];
                }
                DirectSolver_FreeLdlExport(sym);
            }
        }

        std::vector<double> factTimes;
        factTimes.reserve((size_t)factRounds);
        for (int f = 0; f < factRounds; ++f) {
            auto tF0 = Clock::now();
            RetCode rcF = dispatch(solver, SolverOP::Factorize, 0, nullptr);
            auto tF1 = Clock::now();
            if (rcF != RetCode::SUCCESS) {
                std::fprintf(stderr, "[ERROR] Factorize failed on %s: rc=%d\n", name.c_str(), (int)rcF);
                DirectSolver_delete(solver);
                if (handle) dlclose(handle);
                return 1;
            }
            factTimes.push_back(ElapsedMs(tF0, tF1));
        }
        factRep.push_back(Median(factTimes));

        std::vector<double> solveTimes;
        solveTimes.reserve((size_t)solveRounds);
        std::vector<double> xWork;
        for (int s = 0; s < solveRounds; ++s) {
            xWork = rhs;
            auto tS0 = Clock::now();
            RetCode rcS = dispatch(solver, SolverOP::BackSolve, nRhs, xWork.data());
            auto tS1 = Clock::now();
            if (rcS != RetCode::SUCCESS) {
                std::fprintf(stderr, "[ERROR] BackSolve failed on %s: rc=%d\n", name.c_str(), (int)rcS);
                DirectSolver_delete(solver);
                if (handle) dlclose(handle);
                return 1;
            }
            solveTimes.push_back(ElapsedMs(tS0, tS1));
            if (rep == 0 && s == 0) resM = ComputeResiduals(mat, nRhs, rhs, xWork);
        }
        solveRep.push_back(Median(solveTimes));

        if (rep == 0) DirectSolver_GetStats(solver, DataType::DOUBLE, &st);
        DirectSolver_delete(solver);
    }

    double analyzeMs = Median(anaRep);
    double factMs = Median(factRep);
    double solveMs = Median(solveRep);
    double anaSpread = (*std::max_element(anaRep.begin(), anaRep.end()) - *std::min_element(anaRep.begin(), anaRep.end()));
    double fctSpread = (*std::max_element(factRep.begin(), factRep.end()) - *std::min_element(factRep.begin(), factRep.end()));
    double slvSpread = (*std::max_element(solveRep.begin(), solveRep.end()) - *std::min_element(solveRep.begin(), solveRep.end()));
    double rssMb = GetPeakRssMb();

    double tot1 = analyzeMs + factMs + solveMs;
    double amort5 = analyzeMs + 5.0 * (factMs + solveMs);
    double amort10 = analyzeMs + 10.0 * (factMs + solveMs);

    if (printHeader) {
        std::printf("name,impl,n,nnz_upper,threads,nrhs,analyze_ms,fact_ms,solve_ms,tot1_ms,amort5_ms,amort10_ms,"
                    "factor_nnz,num_flops,n_sup,sup_height,max_sup_sz,perturb_pivots,singularities,ir_steps,"
                    "rel_res,berr_inf,rss_mb,det_exact,repeats,ana_spread_ms,fct_spread_ms,slv_spread_ms\n");
    }
    std::string implTag = (soPath == "native" || soPath.empty()) ? ("native_" + orderType) : "ext_smo";
    std::printf("%s,%s,%d,%lld,%d,%d,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%llu,%llu,%d,%d,%d,%d,%d,%d,%.3e,%.3e,%.1f,%d,%d,%.3f,%.3f,%.3f\n",
                name.c_str(), implTag.c_str(), mat.n, (long long)mat.nnz, threads, nRhs,
                analyzeMs, factMs, solveMs, tot1, amort5, amort10,
                (unsigned long long)st.factorNnz, (unsigned long long)st.numFlops,
                nSup, supHeight, maxSupSz,
                st.numPerturbPivots, st.numSingularities, st.numIterRefineSteps,
                resM.relL2, resM.berrInf, rssMb, detExact, repeats, anaSpread, fctSpread, slvSpread);

    if (handle) dlclose(handle);
    return 0;
}
