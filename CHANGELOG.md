# Changelog — External LDL^T SMO Module

## v2.1 (2026-12-09) — LP/NLP/OPF Optimization KKT Specialist Upgrade
### Added
- **Pre-MC64 Symmetric Ruiz Equilibration (`smo_matching.hpp`)**: Runs 8-iteration parallel symmetric Ruiz equilibration *before* constructing MC64 log-costs, symmetrizing row norms (`c(i,j) == c(j,i)`) so long MC64 cycles preserve exact `|A_scaled(i,j)| == 1.0`, plus dense-hub infinity-norm capping and barrier-regularized IPM KKT Ruiz scaling (when `zero_diag == 0` but weak barrier diagonals or >1e4 dynamic range exist).
- **Unpaired Zero-Diagonal Rescue (`smo_matching.hpp`)**: Rescues residual unpaired zero-diagonal rows (e.g., from odd cycles on nonconvex QP KKT matrices like `ncvxqp7`) by pairing with strongest available 1×1 neighbors (`ncvxqp7` perturbations `55 -> 3`, residual `6.1e+06 -> 9.6e-12`).
- **DIAG-FIRST ZN Pairing & Selective ZZ-Only Asymmetric Low-to-High 2×2 Supernode Lift (`smo_driver.hpp`)**: Eliminates the 1.7×–3.1× pattern bloat of full 2×2 block completion! For ZN pairs (one healthy diagonal, one zero/tiny), orders the healthy diagonal first so Schur-complement fill stabilizes the partner with zero pattern inflation (`patRat = 1.00x`); for true ZZ pairs (both zero/tiny diagonal), orders higher-degree first and applies strictly-symmetric Low-to-High lift so `(hi, lo)` unconditionally forms a 2-column fundamental supernode; pins all 2×2 partners as the last child in DFS post-order. Slashes KKT fill on `TSOPF_FS_b300_c3` (-36% `nnzL`, -56% FLOPs, 0 perturbations), `HTC_336` (-73% `nnzL`, -80% FLOPs, 0 perturbations), `ncvxqp7` (-31% `nnzL`), `aug3dcqp` (-39% `nnzL`), and restores `blockqp1` parallelism (`sup_height 1002 -> 5`, 2.6× Fact / 12× Solve speedup).
- **Post-ND Front-Guarded Degree-1 Slack Absorption (`smo_preprocess.hpp`, `smo_driver.hpp`)**: For barrier-regularized LP/NLP KKT systems with 1-to-1 bound/slack leaves (`c-64/67/70/71/72/73/c-big`), holds out direct degree-1 leaves during ND and absorbs them immediately after their core parent *only* when the parent sits in a low-front region (`upperCoreDeg <= 8`), cutting `n_sup` by 2.4×–5.8× while preserving low top-separator FLOPs.
- **2 New KKT Unit Tests (`tests/test_smo_unit.cpp`)**: `zz_kkt_dense_hubs_806` (TSOPF-like ZZ pairs + dense hubs) and `ipm_kkt_deg1_slacks_1152` (barrier-regularized IPM KKT with degree-1 slacks).

### Fixed
- **ScopedThreadPool Lifetime Safety & OpenMP Affinity Recovery (`smo_types.hpp`, folded from v2.0.1)**: Eliminated stack-capture race in `ParallelIndex` via `std::shared_ptr<BatchState>` + `pendingHelpers` barrier (10/10 stress pass on `rail_20209`) and widened worker/main affinity under `OMP_PROC_BIND=close OMP_PLACES=cores` (3.78× `Analyze` recovery on `cfd1`).

---

## v2.0 (2026-12-09) — Production High-Quality Parallel SMO Release
### Added
- **Partition-Preserving Multilevel V-Cycle (`RefineBisectionVCycle`)**: KaHIP-style constrained re-coarsening + uncoarsening refinement on top 2 ND levels (monotonically non-increasing separator weight, cuts 3D `numFlops` and improves `nlpkkt80`, `CurlCurl_3`, `Flan_1565`).
- **Connected-Front Exact Halo-MD (`OrderLeafHaloMD(..., connectedMode=true)`)**: Constrains small-leaf elimination to grow a single contiguous front while minimizing outer-halo external degree, slashing supernode fragmentation (`n_sup`) by 2×–3× and resolving in-supernode Bunch-Kaufman pivoting starvation on saddle-point systems (`mario002`/`darcy003` residual improved from `6.8e-3` to `1.9e-12`).
- **Band-Edge Budget Guard & High-Degree Fast Path**: Caps Dinic wide-band flow at 250K edges and scales FM negative-move budgets for high-average-degree biological/correlation graphs (`mouse_gene` `Analyze` reduced from 36s to ~16s while retaining 1.34×–1.73× Fact/Solve speedups).
- **Large Rank-Deficient MC64 Guard**: Caps total Dijkstra relaxations and per-row search depth for >2M-row rank-deficient pattern graphs (`GAP-road`).

### Changed
- Unified leaf stopping thresholds (`leafN=40`, `leafW=52` for 1×1, `leafW=56` for 2×2 matched) and balanced degree-2 chain chunk size (`B=16`), restoring `maxImbal=0.58` for irregular 3D clusters (`Ga*`/`Si*`) while keeping V-Cycle balance tight on structured grids.

### Modified Files (vs v1.1)
- `src/smo_ordering.hpp`: V-Cycle, Connected-Front Halo-MD, wide-flow edge guard, adaptive trial/FM budgets.
- `src/smo_preprocess.hpp`: Tuned balanced degree-2 chain chunk (`B=16`) with optional `NCS_EXT_SMO_CHAIN_B` override.
- `src/smo_matching.hpp`: Rank-deficient >2M-row Dijkstra budget guard.
- `src/smo_driver.hpp`: Passes `has2x2Pairs` flag into `OrderCoreGraph`.

---

## v1.1 (2026-12-09) — Multilevel Quality, Exact MC64 Duals & Chain Chunking
### Fixed
- **MC64 Dual Update Order Bug**: Moved Duff-Koster dual updates before augmenting-path `colToRow` mutation, achieving exact `maxScaled = 1.000` and `zeroDiagUnpaired = 0` on `mario002`/`nlpkkt80`.
- **High-Degree Over-Coarsening Collapse**: Added density-guarded coarsening termination (`dens > 0.12` for `n <= 1500`) and strict balance filtering in `ComputeInitialSeparator`, fixing `Ga19As19H42`/`Si41Ge41H72`/`mouse_gene` separator blowups.
- **`CurlCurl` Diagonal Threshold**: Tightened MC64 trigger from `1e-8` to `1e-13 * rowMax`.

### Added
- **Direct Vertex-Separator Growing (`GrowVertexSeparatorDirect`)** alongside GGGP + Exact Bipartite Min-Vertex-Cover.
- **1-Sided Sheet-Flattening FM (`RefineVertexSeparator1Sided`)** + expanded Wide-Band Dinic Flow (`maxBandSize=24000`).
- **Balanced Binary-Tree Degree-2 Chain Reduction** (`B=20`) preventing `relaxSupernodes=2` 164×164 zero-panel bloat on `Spielman_k*`.
- **Recursive ND for Large Separators (`cntS > 400`)** replacing naive degree-sort fallback.

---

## v1.0 (2026-12-08) — Initial Zero-Dependency Parallel C++17 SMO Architecture
### Added
- Clean 5-header zero-dependency C++17 core (`smo_types.hpp`, `smo_matching.hpp`, `smo_preprocess.hpp`, `smo_ordering.hpp`, `smo_driver.hpp`) physically separated from thin `.so` adapter (`ncs_ext_smo.cpp`).
- Adaptive MC64 / symmetric Ruiz equilibration + Duff-Pralet 2×2 cycle decomposition.
- Dense hub isolation, exact deg-1 peeling, deg-2 chain reduction, exact closed-neighborhood twin compression.
- Multilevel SHEM ND + Dinic bipartite min-vertex-cover + 2-sided FM + Halo-MD + exact symmetric 2×2 pattern completion + Liu subtree-size-sorted DFS post-ordering.
- Standalone unit tests (`tests/test_smo_unit.cpp`) and portable CLI benchmark harness (`bench/benchmark_smo.cpp`, `bench/run_smo_bench.py`).
