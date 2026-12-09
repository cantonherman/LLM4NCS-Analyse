# Experiment, Diagnostic & Ablation Log — External LDL^T SMO

## 1. Stage 1 Discovery: Post-Order Elimination Tree Invariant
- **Observation**: A minimal identity-permutation SMO probe with valid `parent[i] > i` passed `ValidateSmoResult` (`NCS_LDL_SMO_STRICT=1`), but hung indefinitely inside `SupernodalLDL::Factorize` (4 threads spinning at 400% CPU).
- **Root Cause**: `SupernodalLDL` assumes `perm` and `parent` form a **true DFS post-order** (every subtree rooted at $j$ spans a contiguous index interval $[j - \text{sz}(j) + 1, j]$).
- **Fix & Theorem**: Implemented Liu path-compression etree + subtree-size-sorted iterative DFS post-ordering. For every symmetrically completed 2×2 pivot pair $(k, k+1)$, $k$ is the unique child of $k+1$ in the etree, proving $(k, k+1)$ remains strictly adjacent with `parent[newK] == newK + 1` under any DFS post-order. Verified in `test_smo_unit.cpp` (`minDesc[i] == i - subSz[i] + 1`).

---

## 2. Matrix Structural Profiling (`inspect_graph`)
Graph diagnostics on LDL30 and 11 extra SuiteSparse real symmetric matrices revealed five distinct structural regimes:
1. **Subdivided Degree-2 Chains**: `Spielman_k200` (2.687M rows, **99.992%** degree-2, only 202 core junctions), `Spielman_k300` (9.045M rows, **99.997%** degree-2, 302 core junctions).
2. **Dense Arrowhead / Linking Constraints**: `boyd1` (93K rows, exactly 18 dense zero-diag hubs of degree 93,261; native SCOTCH blew up to 1.145B `factorNnz` and 98s `Fact`), `boyd2` (466K rows, 11 hubs + 186K degree-1 zero-diag leaves).
3. **Multi-DOF Exact Twin Blocks**: `Cube_Coup_dt0/6` (2.16M rows, exact **4×** twin compression / **16×** edge reduction), `Long_Coup_dt0/6` (1.47M rows, **4×**), `Flan_1565` (1.56M rows, **3×**), `bcsstk17` (**2.1×**), `ex9` (**2.0×**).
4. **Saddle-Point / Indefinite Zero-Diagonal Systems**: `nlpkkt80/120` (48.2% zero-diag 3D KKT grid), `mario002`/`darcy003` (40% zero-diag 2D Darcy), `aug3dcqp`, `ca/fl/pa/tx2010` & `cond-mat-2005` (100% zero-diag; native SCOTCH crashed on `fl2010` and failed on `tx2010`).
5. **High-Degree 3D DFT & Correlation Graphs**: `Ga19/41`, `Si41/87` (`avgDeg = 43..80`), `mouse_gene` (`avgDeg = 641`, `maxDeg = 8031`, 2,072 components).

---

## 3. Iterative Optimization & Ablation Results (16 threads, EPYC 9T24)

### Iteration v1.0 -> v1.1 (Fixing 5 Root Causes)
| Root Cause Identified in v1.0 | Fix in v1.1 | Measured Impact |
|---|---|---|
| High-degree graphs (`Ga19`, `Si41`, `mouse_gene`) over-coarsened to `n=135` (`dens=0.44..0.82`) causing `BipartiteMinVertexCover` to collapse (`wS=100%`) and fall back to naive degree sort | Density-guarded coarsening stop (`dens > 0.12` at `n<=1500`) + Direct Vertex-Separator Growing (`GrowVertexSeparatorDirect`) + strict balance filter (`min(wA,wB) >= 0.15*(wA+wB)`) + recursive ND on large separators | `Ga19As19H42` `Fact`: `160.6s -> 13.3s` (**12×**; beats SCOTCH 16.1s & METIS 16.8s); `Si41Ge41H72` `Fact`: `281.2s -> 26.0s` (**10.8×**; beats SCOTCH 30.4s & METIS 32.0s) |
| 3D grid separators (`nlpkkt80`: `wS = 21,492` vs theoretical `12,800`) left jagged 2-cell staircases due to `maxBadMoves=350`, missing 1-sided FM, and `maxBandSize=6000` | Added 1-Sided Sheet-Flattening FM (`RefineVertexSeparator1Sided`), scaled 2-Sided FM negative-move budget up to 4500, expanded Wide-Band Dinic Flow to 24K nodes | `nlpkkt80`: `factorNnz` `2.53B -> 1.95B` (-23%), `numFlops` `23.5T -> 15.1T` (-36%), `Fact` `37.7s -> 24.7s` (**1.51× faster than SCOTCH**, beating METIS 26.1s) |
| Pure sequential degree-2 chain elimination triggered `relaxSupernodes=2` to pack 164 chain columns into 164×164 dense zero panels (`Spielman_k200`: `452M` `factorNnz`) | Balanced binary-tree chain elimination down to chunk size `B` (`B=16`) | `Spielman_k200`: `factorNnz` `452M -> 69.6M` (-85%), `numFlops` `26.2B -> 0.72B` (-97%), `sup_height` `329 -> 14`, `Analyze` `5.62s -> 0.83s` (**6.8×**) |
| MC64 dual update executed *after* augmenting `colToRow`, corrupting dual feasibility | Moved Duff-Koster dual update strictly *before* augmentation loop | Verified exact `maxScaled = 1.000` and `zeroDiagUnpaired = 0` on `mario002` and `nlpkkt80` |

### Iteration v1.1 -> v1.2 / v2.0 (Supernode Width, Pivoting Stability & V-Cycle)
- **Diagnostic (`diag_gems`)**: Revealed why `ecology1` (-48% `factorNnz`) had slower `Solve` (113ms vs SCOTCH 57ms) and why `mario002` had 602 perturbations (`rel_res=6.8e-3`) despite exact MC64 (`minPairOff = 1.000`, `zeroDiagUnpaired = 0`): unconstrained `Halo-MD` fragmented leaves into 2×–3× too many narrow supernodes (`ecology1`: 113K vs 39K; `mario002`: 17.6K vs 9.5K, starving in-supernode Bunch-Kaufman pivoting).
- **Connected-Front Halo-MD Ablation (`ecology1` & `mario002`)**:
  - `ecology1`: `conn=0, L=120` (`n_sup=112K, Fact=271ms, Solve=112ms`) -> `conn=1, L=48` (`n_sup=23.7K, Fact=221ms, Solve=39.4ms`, **2.84× faster Solve**, beating SCOTCH 57ms & METIS 61ms!).
  - `mario002`: `conn=0` (`n_sup=17.6K, perturb=602, rel_res=6.8e-3, Solve=82.6ms`) -> `conn=1` (`n_sup=6.7K..8.4K, perturb=76..199, rel_res=1.9e-12`, **9 orders of magnitude better accuracy**, `Fact=95ms, Solve=62ms`, beating SCOTCH & METIS!).
- **Partition-Preserving V-Cycle + Band-Edge Guard + `maxImbal=0.58`**:
  - Reduced `mouse_gene` `Analyze` from 36.2s -> 16.0s (1.55× faster than SCOTCH 24.8s) and RSS from 8.4 GB -> 2.8 GB.
  - Improved unseen holdout `Flan_1565` (1.56M rows, 117M edges) to `Fact 1.18×`, `Solve 1.21×`, `Analyze 1.54×`, `numFlops -16%`, `RSS -1.8 GB`.
  - Restored `maxImbal=0.58` to preserve irregular 3D cluster necks (`Ga19As19H42` `7.61T`, `Si41Ge41H72` `16.74T`).
- **Full 30-Matrix `LDL30` Dedicated Cluster Verification (`worker01`, 16t, `JOBID=2349`)**:
  - 30/30 completed cleanly with `ext_smo` v2.0 (native SCOTCH failed on `fl2010`); across all 29 comparable matrices: **Geomean `Analyze` 1.86×, `Factorize` 1.95×, `BackSolve` 1.46×, `Amort10` 2.00×**.
  - Unseen XL highlights: `nlpkkt120` (3.54M rows) `Fact` `429.3s -> 244.0s` (**1.76×**), `Solve` **1.51×**, FLOPs **-44.4%**, RSS **-25.1 GB**; `Si87H76` `Fact` **1.70×**; `GAP-road` `Fact` **17.05×**; `Spielman_k400/k500/k600` `Fact` **3.04×/3.12×/4.59×**; `boyd1` `Fact` **5,800×**.

---

## 4. Iteration v2.0 -> v2.1: LP/NLP/QP/OPF Optimization KKT Suite (`OPT_KKT_32`)
Downloaded 28 additional real symmetric indefinite optimization KKT matrices from SuiteSparse (`Schenk_IBMNA`, `GHS_indef`, `TSOPF`, `IPSO`, `Zaoui/kkt_power`) into `/data/shared/datasets/SuiteSparse/` alongside 5 existing KKT matrices (`nlpkkt80`, `nlpkkt120`, `boyd1`, `boyd2`, `aug3dcqp`), forming a 32-matrix main KKT suite (+ `nlpkkt120` XL).

### Structural Diagnostics & 5 KKT Root Causes Exposed on v2.0
1. **2×2 Block-Union Pattern Bloat (`patRat = 1.72×–3.10×`)**: Full `y -> pairPeer[y]` completion inflated `pat0` by 3.10× on `TSOPF_FS_b300_c3`, 2.96× on `ncvxqp7`, 2.21× on `HTC_336_4438`, 1.90× on `boyd2`, and 1.72× on `blockqp1`.
2. **Asymmetric MC64 Costs on Long Cycles & Uncapped Dense Hubs**: Unsymmetrized `logRowMax[i] - log|A(i,j)|` yielded `logR != logC`, producing weak off-diagonal pairs (`9.7e-6`) and 43 unpaired zero-diag rows on `ncvxqp7` (`55` perturbations, `rel_res=6.1e+06`), and `maxScaled=3,190` on `TSOPF_FS_b300_c3`.
3. **1-to-1 Degree-1 Bound-Slack Fragmentation on Barrier-Regularized IPM KKT (`c-64..c-big`)**: `c-73` had 82,429 degree-1 leaves attached 1-to-1 to core primal variables (`1leaf=82429, 2leaves=0`); peeling all leaves created `n_sup=47,669` (10× METIS), slowing BackSolve 4.5× despite 64% fewer `factorNnz`.
4. **`blockqp1` Serialized Supernode Chain (`sup_height=1002` vs METIS `4`)**: Full 2×2 block completion homogenized all 20,000 triplets so relaxed supernode splitting chained 1,000 60-col chunks serially.

### Single-Factor Ablations Proving Each v2.1 Component
- **Ablation 1 (`PAT0_HILO` vs `PAT2_DEF`)**: Removing redundant `y -> pairPeer[y]` expansion and ordering higher-degree first in 2×2 pairs immediately fixed `blockqp1` (`sup_height 1002 -> 4`, Fact `41.8 -> 16.2ms`, Solve `15.5 -> 1.29ms`, `-19.5% nnzL`), cut `TSOPF_FS_b300_c3` `nnzL` by `-41%` (`75.5M -> 44.3M`), `ncvxqp7` by `-30%`, `aug3dcqp` by `-33%`, and `HTC_336_4438` by `-63%`.
- **Ablation 2 (`Pre-Ruiz` + `Zero-Diag Rescue` isolation)**: Pre-MC64 Symmetric Ruiz equilibration + unpaired zero-diag rescue dropped `ncvxqp7` perturbations `43 -> 3` and residual `2.7e+05 -> 1.2e-11` (16 orders of magnitude!), and cleared `OPF_10000` perturbations `1 -> 0` (`ir 2 -> 0`, Solve `7.5 -> 1.9ms`).
- **Ablation 3 (`ZZ-Only Low-to-High Lift` + `Post-ND Front-Guarded Deg-1 Absorption`)**:
  - Selective Low-to-High lift eliminated `TSOPF_FS_b300_c3` perturbations (`105 -> 0`, `48.2M nnzL` beating METIS `50.3M`) and `TSOPF_FS_b39_c30` (`1015 -> 2`, `res=5.3e-10`), while keeping `blockqp1` at `sup_height=4..5` and `HTC_336` at `0` perturbations (`5.08M nnzL` beating METIS `6.11M`).
  - Post-ND front-guarded degree-1 leaf absorption (`upperCoreDeg <= 8`) slashed `n_sup` on `c-73` (`47,669 -> 8,173`, 5.8×), `c-big` (`48,397 -> 13,875`, 3.5×, beating METIS `33,348`), and `c-71` (`12,599 -> 5,274`, beating METIS `6,821`), while keeping FLOPs 34%–65% lower than METIS.
