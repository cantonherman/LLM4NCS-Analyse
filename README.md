# External High-Performance LDL^T SMO Module for NCSolver 3.7.3+

Zero-dependency, strict C++17 (`-Wall -Wextra -Werror`), deterministic-capable, cross-architecture (`x86_64` & `aarch64`) **Symbolic Matching & Ordering (SMO)** engine implementing the NCSolver 3.7.3 `NcsLdlSmoExport.h` ABI contract.

Designed with **physical decoupling** between the header-only algorithmic core (`src/smo_*.hpp`, ready for zero-copy internal source integration) and the thin `.so` bypass adapter (`src/ncs_ext_smo.cpp`), with primary focus on **high-quality ordering and matching that accelerates downstream `Factorize`, `BackSolve`, and amortized multi-solve workloads** while also speeding up `Analyze`.

---

## Architecture & Repository Layout

```text
.
├── README.md                          # Build, run & integration guide
├── CHANGELOG.md                       # Version history (v1.0 -> v1.1 -> v2.0 -> v2.1)
├── VERSION                            # Current release version tag (v2.1)
├── build.sh                           # Strict C++17 (-Wall -Wextra -Werror) shared-library build script
├── src/                               # Core delivery sources (zero third-party dependencies)
│   ├── smo_types.hpp                  # [Core] WeightedGraph, deterministic SplitMix64, scoped C++17 thread pool
│   ├── smo_matching.hpp               # [Core] Pre-Ruiz symmetric MC64 matching, dense-hub capping, zero-diag rescue
│   ├── smo_preprocess.hpp             # [Core] Dense hub isolation, deg-1/balanced deg-2 chains, exact twin compression
│   ├── smo_ordering.hpp               # [Core] Parallel multilevel ND + V-Cycle + 2S/1S FM + Dinic flow + Connected Halo-MD
│   ├── smo_driver.hpp                 # [Core] DIAG-FIRST ZN / ZZ-only Low-to-High lift, post-ND deg-1 absorption, Liu post-order
│   ├── ncs_ext_smo.cpp                # [Adapter] Thin C ABI entry (`ncs_ldl_external_smo`), single malloc block packing
│   └── exports.map                    # Linker version script (exports only `ncs_ldl_external_smo`)
├── tests/
│   └── test_smo_unit.cpp              # Standalone unit & strict ABI contract verifier (10 tests: edge cases + KKT + determinism)
├── bench/
│   ├── benchmark_smo.cpp              # Portable CLI end-to-end benchmark (zero hardcoded paths)
│   ├── run_smo_bench.py               # Multi-matrix orchestrator supporting "name path" lists
│   └── mtx_reader.hpp                 # Parallel MatrixMarket (.mtx / .mtx.gz) upper-CSR reader
├── docs/
│   ├── STAGE1_HANDOVER.md             # Stage 1 Handover Gate specification & ABI invariants
│   └── EXPERIMENT_LOG.md              # Iterative engineering, diagnostics & ablation log
├── logs/                              # Raw benchmark CSV logs (LDL30 + OPT_KKT_32 + scaling)
├── scripts/
│   └── make_release_bundle.sh         # Offline ZIP-friendly release manifest & SHA-256 generator
└── releases/
    └── v2.1/                          # Offline delivery bundle (REPORT.md, RELEASE_MANIFEST.md, SHA256SUMS)
```

---

## Core Algorithmic Highlights (v2.1)

1. **Pre-Equilibrated Symmetric MC64 & Barrier-KKT Scaling (`smo_matching.hpp`)**
   - Automatically distinguishes healthy-diagonal matrices (fast-path skipping 2×2 fill), barrier-regularized IPM KKT systems (`c-64..c-big`: parallel Symmetric Ruiz equilibration with zero 2×2 fill overhead), dense-hub-only zero-diagonal KKT (`boyd1`), and sparse saddle-point/OPF KKT systems (8-iter Pre-MC64 Symmetric Ruiz equilibration symmetrizing MC64 log-costs `c(i,j) == c(j,i)` so long cycles preserve `|A_scaled(i,j)| == 1.0`, dense-hub infinity-norm capping, exact Duff-Koster MC64 dual updates, Duff-Pralet 2×2 cycle decomposition, and residual zero-diagonal rescue).
2. **Exact Structural Preprocessing & Post-ND Bound-Slack Absorption (`smo_preprocess.hpp`, `smo_driver.hpp`)**
   - **Dense Hub / Arrowhead Isolation**: Isolates linking constraints (`boyd1`, `boyd2`, `blockqp1`, `c-73`, `TSOPF`) to the elimination root without over-stripping dense 3D meshes.
   - **Post-ND Front-Guarded Degree-1 Slack Absorption**: Holds out 1-to-1 degree-1 bound/slack leaves (`c-64..c-big`) during ND and absorbs them immediately after their core parent *only* in low-front regions (`upperCoreDeg <= 8`), cutting `n_sup` by 2.4×–5.8× without inflating top-separator FLOPs.
   - **Balanced Degree-2 Chain Reduction (`B=16`)**: Collapses subdivided paths (`Spielman_k*`, `GAP-road`, `G3_circuit`) via balanced binary trees down to 16-column leaf chains.
   - **Exact Closed-Neighborhood Twin Compression**: Hash + exact verification merges indistinguishable multi-DOF FEM nodes (`Cube_Coup`/`Long_Coup` 4×, `Flan_1565` 3×, `bcsstk17` 2.1×).
3. **High-Quality Parallel Multilevel Nested Dissection (`smo_ordering.hpp`)**
   - **Density-Guarded SHEM Coarsening** prevents high-degree 3D DFT/bio graphs (`Ga*`, `Si*`, `mouse_gene`) from over-coarsening into cliques.
   - **Dual-Strategy Initial Separator**: Combines multi-start GGGP + Exact Bipartite Minimum-Weight Vertex Cover (Dinic Max-Flow) with Direct Vertex-Separator Growing (`GrowVertexSeparatorDirect`) under strict balance selection.
   - **3-Stage Separator Refinement**: 2-Sided FM + 1-Sided Sheet-Flattening FM + Ashcraft-Liu 3-Layer Wide-Band Exact Min-Vertex-Cut (Dinic, edge-budget guarded).
   - **Parallel Multi-Trial Top Cuts + Partition-Preserving V-Cycles**: Evaluates up to 8 independent top-level cuts in parallel and applies KaHIP-style V-Cycle refinement on top 2 levels (monotonically non-increasing separator weight).
   - **Connected-Front Boundary-Aware Exact Halo-MD**: Minimizes fill into outer separators while constraining small leaves to grow a single contiguous front, cutting supernode fragmentation by 2×–3× and improving both BLAS-3 efficiency and in-supernode Bunch-Kaufman pivoting.
4. **DIAG-FIRST ZN Pairing, Selective ZZ-Only Low-to-High Lift & Strict Post-Order (`smo_driver.hpp`)**
   - Eliminates the 1.7×–3.1× pattern bloat of full 2×2 block completion: ZN pairs order the healthy diagonal first (zero pattern inflation, `patRat = 1.00x`); true ZZ pairs apply strictly-symmetric Low-to-High lift guaranteeing an exact 2-column fundamental supernode; Liu path-compression etree + subtree-size-sorted iterative DFS post-ordering with 2×2 partner last-child pinning guarantees strict contiguous post-order and unconditional 2×2 adjacency.
   - Zero accesses to `NcsLdlSmoContext::reserved[]`, single C `malloc()` 8-byte aligned snapshot block, bit-exact deterministic output across runs, and OpenMP affinity-aware `ScopedThreadPool` (`OMP_PROC_BIND=close` safe).

---

## Build & Verification

### 1. Build External Shared Library (Strict C++17, Zero Warnings)
```bash
# Host baseline (-O2) and optimized (-O3)
NCS_ROOT=/path/to/NCSolver.3.7.3 OPT_LEVEL=O2 ./build.sh
NCS_ROOT=/path/to/NCSolver.3.7.3 OPT_LEVEL=O3 ./build.sh
```

### 2. Build & Run Standalone Unit Tests
```bash
g++ -std=c++17 -O2 -Wall -Wextra -Werror -pthread \
    -Isrc -I"${NCS_ROOT}/include" \
    tests/test_smo_unit.cpp -o tests/test_smo_unit
./tests/test_smo_unit
```

### 3. Build & Run Portable End-to-End Benchmark Harness
```bash
g++ -std=c++17 -O3 -Wall -Wextra -Werror -pthread -fopenmp \
    -I/path/to/openmpi/include -I"${NCS_ROOT}/include" -Ibench \
    bench/benchmark_smo.cpp \
    -L"${NCS_ROOT}/lib" -L/path/to/openmpi/lib \
    -Wl,-rpath,"${NCS_ROOT}/lib":/path/to/openmpi/lib \
    -lNCSolver -lmpi -ldl -lz -o bench/benchmark_smo

# Single matrix (strict ABI validation + determinism verification)
NCS_LICENSE_PATH=/path/to/NCS.lic ./bench/benchmark_smo \
    --matrix /path/to/matrix.mtx.gz --name my_mat \
    --so ./libncs_ext_smo.so --threads 16 --fact_rounds 1 --solve_rounds 3 \
    --iter_ref 2 --strict 1 --det_check 1 --header 1

# Matrix list ("name path" per line)
NCS_LICENSE_PATH=/path/to/NCS.lic python3 bench/run_smo_bench.py \
    --bin ./bench/benchmark_smo --matrix_list /path/to/matrices.txt \
    --so ./libncs_ext_smo.so --threads 16 --strict 1 \
    --out logs/custom_run.csv
```

### Internal Source-Level Integration Guide
Copy only the 5 zero-dependency headers (`src/smo_types.hpp`, `src/smo_matching.hpp`, `src/smo_preprocess.hpp`, `src/smo_ordering.hpp`, `src/smo_driver.hpp`) into the solver source tree (e.g., `src/ncs/linear/direct/supernodal/extsmo/`) and call `ncs_ext_smo::RunExternalSmo(input, out, ctx)` directly—no `.so` loader or `ncs_ext_smo.cpp` required.
