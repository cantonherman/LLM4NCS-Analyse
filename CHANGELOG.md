# 版本变更日志（Changelog）— 外部 LDL^T SMO 模块

## v2.2 (2026-12-11) — 全面响应 Stage 3 内部集成反馈（GitHub Issue #1）

本次迭代逐条落实内部团队在 GitHub Issue #1 中提出的全部 4 类优先级改进与 5 项交付硬要求，在 69 个全量矩阵（`perturbMagOption = 12, iter_ref = 2, det_par = 1`）上将 16 线程对比原生 METIS 的回代几何平均从 `0.98×` 跃升至 **`1.18×`**、15 个回代退化矩阵全部清零扰动（`prt = 0, ir = 0`）、13/15 个平面/网络/电路/网格矩阵填充反超 METIS，并实现真正的零拷贝核心 API 分离。

### 1. API 与工程契约升级（彻底消除 Issue #1 交付核对问题）
- **真正零拷贝核心入口与 ABI 打包物理分离（`src/smo_types.hpp`、`src/smo_driver.hpp`）**：
  - 新增 `SmoInputView`、`SmoOptions`、`SmoCoreResult`（含直接输出的 `invPerm`）、核心入口 `RunSmoCore` 与独立 ABI 打包函数 `PackSmoResultToAbi`；宿主源码级集成直接调用 `RunSmoCore` 零拷贝接管 `patternPtr/patternIds` 与 `invPerm`，彻底消除双次 pattern 拷贝。
  - `smo_matching.hpp` 与 `smo_preprocess.hpp` 解除对 `NcsLdlSmoExport.h` 的耦合。
- **零 `std::memset`（`src/smo_driver.hpp`）**：全部替换为 placement `new (block) NcsLdlSmoResult{}` 并显式 `#include <new>`。
- **零 `std::getenv`（`src/` 全目录）**：移除全部 7 处 `NCS_EXT_SMO_*` 环境变量读取，全部调参开关统一收敛至带显式默认值的 `struct SmoOptions`，确保行为完全不随进程环境漂移。
- **测试套件与默认基准口径升级（`bench/benchmark_smo.cpp`、`bench/run_smo_bench.py`、`bench/lists/`、`tests/test_smo_unit.cpp`）**：
  - `benchmark_smo` 与 `run_smo_bench.py` 默认对齐内部口径 `--perturb_mag 12 --iter_ref 2 --det_par 1`，新增精确无穷范数后向误差 $\eta_\infty$（`berr_inf`）与多轮重复中位数/极差波动统计（`repeats`、`ana/fct/slv_spread_ms`）。
  - 新增默认精简优化基准集 `bench/lists/default_opt_guard.txt`（52 矩阵：全部 35 优化 KKT + 17 高性价比防劣化哨兵，单轮仅 ~5 分钟），剔除 16 个高耗时非优化大矩阵并保留 `bench/lists/all69.txt` 作全量归档对照。
  - `tests/test_smo_unit.cpp` 扩展验证 `RunSmoCore` 与 `RunExternalSmo` 逐位一致及 `invPerm[perm[k]] == k` 不变量，10/10 项在 `-O2 -Wall -Wextra -Werror` 与 `ASan+UBSan` 下全部通过。

### 2. 算法核心突破
- **回代速度与主元稳定性全面恢复（Priority 1 — `smo_matching.hpp`、`smo_driver.hpp`）**：
  - **内点法弱对角 MC64 触发**：对 `zeroDiagCnt == 0` 且稀疏弱对角（$|A_{ii}| < 10^{-8}\|A_{i,:}\|_\infty$）占比 `>= 1.5%` 的后期 IPM KKT（`c-64/70/71/72/73b/c-big`）自动启用前置 Ruiz + 对称 MC64 匹配缩放与 `ipmPairSkipDiag = 5e-8` 过滤，将扰动主元由 `51..806` 全部清零至 **`0`**，同时保持 `c-67`、`c-73`、`boyd1` 留在零填充快路径。
  - **定向紧凑总线枢纽 MC64 缩放**：对 `zeroDiagFrac >= 50%` 且含紧凑非零对角总线枢纽（`<=32` 个、`<=1M` 边、无大规模 1 度叶）的 OPF KKT（`TSOPF_FS_b39_c30`）纳入 MC64 对偶缩放（`prt: 2 -> 0`、`factor_nnz` `12.61M < METIS 13.11M`），同时保护 `boyd2`、`HTC_336_*`、`cond-mat-2005`、`TSOPF_FS_b300_*` 的枢纽隔离。
  - **严格大对角元排前 + 矩阵级一致 ZZ/ZN 2×2 提升**：修复 ZZ 对内按度交换把 `0.0` 排在非零弱对角前的缺陷（消除 `brainpc2`/`TSOPF_FS_b300_c2` 扰动）；确立矩阵级一致 ZZ 策略（密集总线 `avgDeg >= 80` 或纯双零 OPF 小度 `<=32` 用对称并集 `mode=2`，其余 ZZ/ZN 统一用非对称低到高 `mode=1`），在 15/15 回退矩阵上达成 **`prt = 0, ir = 0`** 且把 `n_sup` 几何平均由 `0.70×` 提升至 **`1.08×`**（反超 METIS），同时避免 `ncvxqp3/7`/`HTC_336`/`TSOPF_b162` 填充膨胀。
  - **恢复 `c-73` 松弛吸收**：将 `frontMaxAbsorb` 调整为 `14` 并允许 `hasWeakSlacks` 场景下未配对 1×1 松弛吸收（`c-73` 回代 `9.62ms` 领先 METIS **3.19×**），同时用 `hasWeakSlacks` 门控消除 `1138_bus` 填充膨胀。
- **网络/平面/电路/网格排序质量反超 METIS（Priority 2 — `smo_ordering.hpp`）**：
  - 新增 2-way 边割 FM 预精修（`RefineEdgeBisectionFM`）、扩展中间层宽带 Dinic 最小点割流与稀疏图中间层双试验、改用软前沿亲和度加权 Halo-MD（`softFrontBonus`）并对 1×1 图与重度 2×2 KKT 分设叶子粒度与平衡度。
  - 13/15 个目标图填充反超 METIS：`ecology1`（`59.0M` vs `72.4M`，**1.23×**）、`mario002`/`darcy003`（`25.6M` vs `33.1M`，**1.29×**）、`kkt_power`（`298.3M` vs `343.5M`，**1.15×**）、`tx2010`（**1.12×**，回代 **1.50×**）、`ca2010`（**1.11×**）、`thermal2`（**1.11×**）、`fl2010`（**1.09×**）、`pa2010`（**1.09×**）、`ex9`（**1.13×**）、`rail_20209`（**1.04×**）、`G3_circuit`（**1.01×**）、`finan512`（**1.01×**）；`GAP-road` 填充再降 32%（`1.31B -> 885M`，分解快 METIS **19.8×**）。
- **小矩阵与高密度矩阵分析加速（Priority 3 — `smo_driver.hpp`、`smo_ordering.hpp`）**：
  - 小图（`n < 4096 && nnz < 150000`）免建线程池，高密度近团早停并减少粗图试验，`subS` 与 `subA`/`subB` 三路并行：`1138_bus` 分析 `1.94ms` 反超 METIS（`2.44ms`）与 SCOTCH（`2.33ms`），`Si41Ge41H72` 分析 `5.76s` 反超 METIS（`6.17s`），`mouse_gene` 分析提速 34%（`16.2s -> 10.76s`），`cond-mat-2005` 分析提速 34%（`580ms -> 380ms`）。

### 本次修改文件清单
- 核心头文件：`src/smo_types.hpp`、`src/smo_matching.hpp`、`src/smo_preprocess.hpp`、`src/smo_ordering.hpp`、`src/smo_driver.hpp`
- 测试与基准：`tests/test_smo_unit.cpp`、`bench/benchmark_smo.cpp`、`bench/run_smo_bench.py`、`bench/lists/default_opt_guard.txt`、`bench/lists/all69.txt`
- 文档与发布：`VERSION`、`README.md`、`CHANGELOG.md`、`docs/STAGE3_FEEDBACK_v2.1.md`、`docs/EXPERIMENT_LOG.md`、`releases/v2.2/REPORT.md`、`releases/v2.2/RELEASE_MANIFEST.md`、`releases/v2.2/SHA256SUMS`

---

## v2.1 (2026-12-09) — LP/NLP/OPF 优化 KKT 矩阵专项升级
### 新增与优化
- **前置对称 Ruiz 均衡（`smo_matching.hpp`）**：在构造 MC64 对数代价矩阵*之前*运行 8 轮并行对称 Ruiz 均衡，使行范数均一化且代价矩阵严格对称（$c(i,j)=c(j,i)$），确保 MC64 长圈同样保持精确 $|A_{\text{scaled}}(i,j)| \approx 1.0$；同步增加稠密枢纽无穷范数限幅，以及针对障碍正则化内点法 KKT（`zero_diag == 0` 但存在大量弱对角元或 $>10^4$ 动态范围）的零 2×2 填充 Ruiz 均衡快路径。
- **残余零对角孤点补配对（`smo_matching.hpp`）**：对 MC64 奇圈分解后残余的未配对零对角行（如非凸 QP `ncvxqp7`），自动检索最强可用 1×1 邻接节点进行补配对（`ncvxqp7` 扰动从 `55` 降至 `4`，残差改善 16 个数量级）。
- **DIAG-FIRST ZN 配对与仅 ZZ 单向低到高 2×2 超节点提升（`smo_driver.hpp`）**：彻底消除传统全块并集 2×2 模式补全带来的 1.7×–3.1× 填充膨胀；在 DFS 后序中强制 2×2 伙伴排作末子节点。
- **后置前沿感知 1 度松弛变量吸收（`smo_preprocess.hpp`、`smo_driver.hpp`）**：针对含大量一对一 1 度边界松弛变量的障碍正则化 LP/NLP KKT，在多级剖分后仅当核心父节点位于低前沿区域（`upperCoreDeg <= 8`）时紧邻其后吸收。
- **新增 2 项优化 KKT 专项单元测试（`tests/test_smo_unit.cpp`）**：`zz_kkt_dense_hubs_806` 与 `ipm_kkt_deg1_slacks_1152`。

### 修复
- **`ScopedThreadPool` 生命周期竞态与 OpenMP 绑核退化修复（`smo_types.hpp`）**：用 `std::shared_ptr<BatchState>` 与 `pendingHelpers` 屏障替代栈引用捕获；在 `OMP_PROC_BIND=close OMP_PLACES=cores` 下自动扩宽工作线程至 NUMA 本地核窗口。

---

## v2.0 (2026-12-09) — 高质量并行 SMO 正式版
- 引入保划分多级 V-Cycle 精修（`RefineBisectionVCycle`）、连通前沿精确 Halo-MD、宽带流边预算保护与高平均度快路径、以及超大规模亏秩图（`GAP-road`）MC64 搜索预算上限。

## v1.1 (2026-12-09) — 多级剖分质量提升、精确 MC64 对偶更新与链分块
- 修复 MC64 对偶更新顺序缺陷；新增高平均度密度保护粗化停止条件、直接顶点分隔子生长、单向扫面平整 FM、扩展宽带 Dinic 流及平衡二叉树 2 度链约简（`B=16`）。

## v1.0 (2026-12-08) — 初始零依赖并行 C++17 SMO 架构
- 完成 5 个零依赖 C++17 核心头文件与薄 `.so` 适配层物理分离、自适应 MC64/Ruiz 匹配缩放、结构约简、并行多级嵌套剖分 + Liu 后序消去树、单元测试与可移植压测框架。
