# 实验、结构诊断与消融记录 — 外部 LDL^T SMO

## 1. Stage 1 关键发现：消去树严格 DFS 后序不变量
- **现象**：仅满足 `parent[i] > i` 的恒等置换探针虽能通过 `ValidateSmoResult`（`NCS_LDL_SMO_STRICT=1`），但进入 `SupernodalLDL::Factorize` 后发生永久死锁（4 线程占满 400% CPU）。
- **根因**：`SupernodalLDL` 隐式要求 `perm` 与 `parent` 构成消去树的**严格 DFS 后序**（任意以 $j$ 为根的子树必须占据连续编号区间 $[j - \text{sz}(j) + 1, j]$）。
- **修复与定理**：实现 Liu 路径压缩消去树 + 按子树规模排序的迭代 DFS 后序（强制 2×2 伙伴排作末子节点），证明任意 2×2 主元对 $(k, k+1)$ 在后序重排后严格保持相邻且 `parent[newK] == newK + 1`。已在 `test_smo_unit.cpp` 中加入严格区间断言（`minDesc[i] == i - subSz[i] + 1`）。

---

## 2. 矩阵结构画像（`inspect_graph`）
对 `LDL30`、11 个额外对称矩阵及 32 个优化 KKT 矩阵的结构诊断揭示出 6 类典型图拓扑：
1. **高比例 2 度细分链**：`Spielman_k200`（268.7 万行，99.992% 为 2 度点，核心交叉点仅 202 个）、`Spielman_k300`（904.5 万行，99.997% 为 2 度点）。
2. **全局稠密箭头 / 耦合约束行**：`boyd1`（9.3 万行，18 行度为 93,261 的零对角耦合行，原生 SCOTCH 膨胀至 11.45 亿非零元、分解耗时 124s）、`boyd2`（46.6 万行，11 个稠密行 + 18.6 万个 1 度零对角叶）、`blockqp1`（6 万行，11 个全局行 + 2 万个独立三元组）。
3. **多自由度精确孪生块**：`Cube_Coup_dt0/6`（216 万行，精确 **4×** 孪生压缩 / **16×** 边缩减）、`Long_Coup_dt0/6`（147 万行，**4×**）、`Flan_1565`（156 万行，**3×**）、`bcsstk17`（**2.1×**）。
4. **稀疏鞍点与双零对角 OPF KKT**：`nlpkkt80/120`（48.2% 零对角 3D 网格）、`mario002`/`darcy003`（40% 零对角）、`TSOPF_FS_b300_c3`（74.4% 零对角 + 4.1 万度稠密耦合行）、`HTC_336`（53% 零对角 + 48% 1 度叶 + 1.48 万连通分量）。
5. **障碍正则化内点法 KKT**：`c-64/67/70/71/72/73/c-big`（无结构零对角，但 99% 行存在弱正则化对角元，且大量 1 度边界松弛变量一对一挂在核心变量上，如 `c-73` 含 82,429 个）。
6. **高平均度 3D DFT 与生物相关图**：`Ga19/41`、`Si41/87`（`avgDeg = 43..80`）、`mouse_gene`（`avgDeg = 641`、`maxDeg = 8031`）。

---

## 3. 迭代优化与消融实验（16 线程，AMD EPYC 9T24）

### 迭代 v1.0 -> v1.1（攻克 5 大基础瓶颈）
| v1.0 暴露根因 | v1.1 修复方案 | 实测收益 |
|---|---|---|
| 高平均度图（`Ga19`/`Si41`/`mouse_gene`）过度粗化至 `n=135`（密度 0.44–0.82），导致最小点覆盖坍塌退回按度排序 | 密度保护粗化停止（`n<=1500` 且 `dens>0.12`）+ 直接顶点分隔子生长 + 严格平衡过滤 + 大分隔子递归 ND | `Ga19As19H42` 分解 `160.6s -> 13.3s`（**12×**，反超 SCOTCH/METIS）；`Si41Ge41H72` 分解 `281.2s -> 26.0s`（**10.8×**） |
| 3D 网格分隔子（`nlpkkt80`）存在锯齿状双层台阶 | 引入单向扫面平整 FM、扩大双向 FM 负增益预算至 4500、扩宽 Dinic 宽带流至 24K 节点 | `nlpkkt80`：`factorNnz` `2.53B -> 1.95B`（-23%），FLOPs `23.5T -> 15.1T`（-36%），分解提速 **1.51×** |
| 纯顺序 2 度链消元触发 `relaxSupernodes=2` 将 164 列打成 164×164 稠密零块（`Spielman_k200` 4.52 亿非零元） | 平衡二叉树 2 度链约简至块长 `B=16` | `Spielman_k200`：`factorNnz` `452M -> 69.6M`（-85%），FLOPs -97%，`sup_height` `329 -> 14`，分析提速 **6.8×** |
| MC64 对偶更新位于增广路径改写 `colToRow` 之后，破坏对偶可行性 | 严格先更新对偶变量再执行路径增广 | `mario002`/`nlpkkt80` 验证精确 `maxScaled = 1.000`、`zeroDiagUnpaired = 0` |

### 迭代 v1.1 -> v2.0（超节点宽度、主元稳定性与 V-Cycle）
- **根因诊断**：无约束 Halo-MD 在叶子内部产生 2×–3× 过多窄超节点（`ecology1` 113K vs 39K；`mario002` 17.6K vs 9.5K），既拖慢回代，又导致鞍点矩阵超节点内 Bunch-Kaufman 主元饥饿（`mario002` 602 扰动、残差 `6.8e-3`）。
- **连通前沿 Halo-MD 消融**：
  - `ecology1`：`n_sup` `112K -> 23.7K`，回代 `112ms -> 39.4ms`（**2.84×**，全面反超 SCOTCH/METIS）。
  - `mario002`：`n_sup` `17.6K -> 8.4K`，扰动 `602 -> 199`，残差 `6.8e-3 -> 1.9e-12`（改善 9 个数量级）。
- **保划分 V-Cycle + 宽带流边预算 + 独占节点 `LDL30` 全量验证（`worker01`，16 线程，`JOBID=2349`）**：
  - 全部 30/30 顺利求解（原生 SCOTCH 在 `fl2010` 崩溃）；29 个可比矩阵几何平均：**`Analyze` 1.86×、`Factorize` 1.95×、`BackSolve` 1.46×、`Amort10` 2.00×**。
  - 超大矩阵亮点：`nlpkkt120`（354 万阶）分解 `429.3s -> 244.0s`（**1.76×**）、回代 **1.51×**、FLOPs **-44.4%**、内存省 **25.1 GB**；`Si87H76` 分解 **1.70×**；`GAP-road` 分解 **17.05×**；`boyd1` 分解 **5,800×**。

---

## 4. 迭代 v2.0 -> v2.1：LP/NLP/QP/OPF 优化 KKT 专项突破（`OPT_KKT_32`）
从 SuiteSparse 新下载 28 个真实数值对称不定优化 KKT 矩阵（连同已有 5 个共 33 个）至 `/data/shared/datasets/SuiteSparse/`，对 v2.0 做深度诊断后锁定 4 个 KKT 专属根因：

1. **2×2 全块并集模式过度膨胀（`patRat = 1.72×–3.10×`）**：`TSOPF_FS_b300_c3` 膨胀 3.10×、`ncvxqp7` 2.96×、`HTC_336_4438` 2.21×、`boyd2` 1.90×、`blockqp1` 1.72×。
2. **非对称 MC64 代价矩阵导致长圈缩放失真与稠密行失衡**：`ncvxqp7` 出现弱非对角配对（最低 `9.7e-6`）及 43 个未配对零对角行（55 扰动、残差 `6.1e+06`）；`TSOPF_FS_b300_c3` 稠密行未限幅导致 `maxScaled = 3,190`。
3. **障碍正则化 IPM KKT 1 度松弛碎片化**：`c-73` 的 82,429 个 1 度叶全部一对一挂在核心变量上，全量前剥导致 `n_sup = 47,669`（METIS 仅 4,475），尽管 `nnzL` 少 64% 但回代慢 4.5×。
4. **`blockqp1` 超节点树退化为串行链（`sup_height = 1002` vs METIS `4`）**：全块 2×2 补全令 2 万个独立三元组结构完全同质，触发松弛超节点切分成 1,000 级串行链。

### 单因子消融结论（奠定 v2.1 最终架构）
- **消融 1（去除冗余 `y -> pairPeer[y]` 扩张）**：`blockqp1` 树高立刻由 `1002 -> 4..5`、分解提速 2.6×、回代提速 12×；`TSOPF_FS_b300_c3` `nnzL` 降 41%；`ncvxqp7` 降 30%；`aug3dcqp` 降 33%；`HTC_336` 降 63%。
- **消融 2（前置对称 Ruiz + 零对角补配对）**：`ncvxqp7` 扰动从 `43 -> 3..4`、残差改善 16 个数量级；`OPF_10000` 扰动清零（`2 -> 0`）、IR 清零（`2 -> 0`），回代提速 4×。
- **消融 3（DIAG-FIRST ZN + 仅 ZZ 低到高提升 + Post-ND 前沿吸收）**：
  - `TSOPF_FS_b300_c3` 扰动 `105 -> 0`（`48.2M nnzL`，反超 METIS `50.3M`）；`HTC_336_4438` 降至 `5.08M nnzL`（反超 METIS `6.11M`，0 扰动）；
  - Post-ND 1 度吸收（`upperCoreDeg <= 8`）将 `c-73` 的 `n_sup` 由 `47,669 -> 8,173`（5.8×）、`c-big` 由 `48,397 -> 13,875`（3.5×，2.4× 优于 METIS）、`c-71` 由 `12,599 -> 5,274`（优于 METIS），同时保住 FLOPs 比 METIS 低 34%–65%。
- **独占节点 `worker01` 最终验收（`JOBID=2358`，16 线程）**：32 矩阵 KKT 几何平均对比原生 SCOTCH 实现 `Analyze` **2.38×**、`Factorize` **1.33×**、`BackSolve` **1.08×**、`Amort10` **1.69×**、`FLOPs` 降 **3.44×**；对比原生 METIS 实现 `Analyze` **1.82×**、`Factorize` **1.03×**、`Amort10` **1.25×**（28/32 胜出）、`FLOPs` 降 **1.29×**；32/32 位精确确定性通过。

---

## 5. 迭代 v2.1 -> v2.2：响应 Stage 3 内部集成反馈（GitHub Issue #1）

内部团队在 69 矩阵公平集成测试（`perturbMagOption = 12, maxIterRefineSteps = 2, deterministicParallel = 1`，见 `docs/STAGE3_FEEDBACK_v2.1.md`）中精准定位了 4 类改进空间与 5 项交付硬要求：
1. **15 个 KKT 矩阵回代退化（`< 0.80×` METIS）**：9 个矩阵因少量主元扰动多走了 2 步迭代精化（`c-70/71/72/73b/c-big` 51–806 扰动、`brainpc2` 3、`TSOPF_FS_b39_c30` 2、`TSOPF_FS_b300_c2` 2、`HTC_336_4438` 1），另 6 个矩阵因超节点碎片化（`n_sup` 为 METIS 的 1.7×–3.1×：`TSOPF_FS_b300_c3`、`c-64`、`a0nsdsil`、`a2nnsnsl`、`aug3dcqp`、`HTC_336_9129`）。
2. **平面/网络/电路图填充偏大**：`fl2010`/`ca2010`/`tx2010`/`pa2010`/`ecology1`/`G3_circuit`/`finan512`/`1138_bus`/`ex9` 的 `factor_nnz` 比 METIS 高 11%–174%。
3. **小矩阵与高密度图分析偏慢**：`mouse_gene`（0.51×）、`cond-mat-2005`（0.58×）、`1138_bus`（0.63×）、`Si41Ge41H72`（0.92×）。
4. **交付契约**：去除 2 处 `std::memset`、去除 7 处 `std::getenv` 改用 `SmoOptions`、拆分零拷贝核心入口 `RunSmoCore` 与 ABI 打包 `PackSmoResultToAbi`、测试默认对齐 `perturbMagOption = 12` 并给出多轮波动与 $\eta_\infty$。

### 受控消融过程与关键发现（统一 `--perturb_mag 12 --iter_ref 2 --det_par 1`）

1. **RC1（50 矩阵阶段实测，暴露 5 处过度耦合根因）**：
   - 在 RC1 中将全部 ZZ 对和 `hiD <= 48` 的 ZN 对设为对称并集 `mode = 2`，虽让 `c-70..c-big`/`brainpc2`/`TSOPF_FS_b300_c2` 扰动清零，但导致 `ncvxqp3/7`/`TSOPF_FS_b300_c3`/`HTC_336`/`c-70..c-big` 填充膨胀 24%–142%，且 `TSOPF_FS_b162_c4` 退化至 `prt = 5`、`HTC_336_9129` 退化至 `prt = 1`。
   - 同步发现：将 `mc64WeakDiagRatio = 1e-8` 无条件用于 `zeroDiagCnt > 0` 使 `boyd1` 仅因 2 个弱行跌出 Ruiz 快路径（分析 `72ms -> 320ms`）；无差别清除 `denseHubCnt <= 32` 使 `boyd2` 的 11 个 9 万度枢纽进入 MC64 Dijkstra（分析 `134ms -> 588ms`）；深层全开 `deepTrials=2` + `wideFlow` 拖慢 `thermal2`/`G3_circuit` 分析并推高 `n_sup`；`maxImbal = 0.55` 挤压小世界图 `cond-mat-2005`（`18.1M -> 23.9M`）；`frontMaxAbsorb = 8` 在新 ND 序下仅吸收 `c-73` 1,486 个叶父节点（`n_sup: 8,173 -> 40,847`）。
2. **Variant A/B/C/E/F/G/H 逐因子剥离与不变量确立**：
   - **纯非对称低到高 `mode = 1`（Variant A）**：立刻修复 `TSOPF_FS_b162_c4`（`prt: 5 -> 0`，`9.23M`）、`HTC_336_9129`（`prt: 1 -> 0`，`12.8ms`）与 `ncvxqp3/7`（`46.5M/37.1M` 零膨胀）。
   - **矩阵级一致 ZZ 模式不变量（Variant G/H）**：消融证实**在同一个矩阵内部混合 `mode=1` 与 `mode=2` 会引发边界主元扰动**（例如 `TSOPF_FS_b300_c3` 在 `zzSymCap=256` 混合时飙升至 `prt=104`，而全 `mode=1` 与全 `mode=2` 均为 `prt=0`；`HTC_336` 同理）。据此确立简洁的矩阵级规则：高平均度密集总线 KKT（`matAvgDeg >= 80 && heavy2x2`）统一全 ZZ `mode = 2`（`TSOPF_FS_b300_c2/c3` 双双 `prt=0`）；纯双零 OPF（`zeroDiagFrac >= 70%`）对小度 ZZ（`<=32`）用 `mode = 2`（`TSOPF_FS_b39_c30` `prt=0, 12.61M < METIS 13.11M` 且 `TSOPF_FS_b162_c4` `prt=0, 9.25M`）；其余全部 ZZ/ZN 统一纯非对称 `mode = 1`。
   - **定向紧凑总线枢纽门控**：仅在 `zeroDiagFrac >= 0.50 && denseHubCnt <= 32 && zeroHubCnt == 0 && deg1Cnt < n/10 && hubEdges <= 1M` 时纳入 MC64，精确覆盖 `TSOPF_FS_b39_c30` 并 100% 保护 `boyd2`/`HTC_336`/`cond-mat-2005`/`TSOPF_FS_b300_*`；`zeroDiagCnt > 0` 恢复 `1e-13` 阈值令 `boyd1` 回归 Ruiz 快路径。
   - **1×1 与重度 2×2 双轨 ND 叶子与平衡度 + `frontMaxAbsorb = 14`**：1×1 与轻量图采用 `leafN=56, leafW=72, softFrontBonus=4, maxImbal=0.58` 且深层试验/流限幅至 `depth<=4/5`（13/15 个平面/网络图填充反超 METIS，且 `cond-mat-2005` 恢复）；重度 2×2 KKT（`num2x2Pairs * 5 >= n`）保持 `leafN>=100, leafW>=120, softFrontBonus<=2, maxImbal=0.55` 以保住 2×2 Bunch-Kaufman 主元窗口（`HTC_336_4438/9129` 双双 `prt=0, slv=12.5ms`）；`frontMaxAbsorb = 14` 立刻将 `c-73` 恢复至 `n_sup = 8,754, slv = 9.62ms`（领先 METIS 3.19×）。

### 独占 `worker02` 最终验收（`JOBID=2938` + `2952`，`AMD EPYC 9T24`，`perturbMagOption = 12`）
- **16 线程全量 69 矩阵**：
  - 对比原生 METIS（69/69）：`Analyze` **1.69×**、`Factorize` **1.05×**、**`BackSolve` 1.18×**、`总耗时(1×)` **1.53×**（61/69 胜）、`Amort5` **1.36×**、`Amort10` **1.28×**（59/69 胜）、`n_sup` **1.08×**；
  - 对比原生 SCOTCH（68/69）：`Analyze` **1.74×**、`Factorize` **1.41×**、`BackSolve` **1.37×**、`总耗时(1×)` **1.79×**（57/68 胜）、`Amort10` **1.60×**、`factor_nnz` **1.61×**、`FLOPs` **3.06×**；
  - 8 线程（50 矩阵）对比 METIS：`Analyze` **1.63×**、`BackSolve` **1.10×**、`Tot1` **1.50×**、`Amort10` **1.21×**；
  - 32 线程（50 矩阵）对比 METIS：`Analyze` **1.78×**、`BackSolve` **1.10×**、`Tot1` **1.62×**、`Amort10` **1.23×**；
  - 全部 15 个回退矩阵清零扰动（`prt=0, ir=0`），`50/50` 确定性双跑通过，最大 $\eta_\infty = 3.39\times 10^{-5} <$ METIS（$3.71\times 10^{-5}$）。
- **默认精简测试集落地**：同步固化 `bench/lists/default_opt_guard.txt`（52 矩阵：35 优化 KKT + 17 防劣化快跑哨兵，默认 `perturbMagOption = 12`），后续迭代免跑 16 个耗时非优化巨型矩阵，单轮压测压降至 ~5 分钟。

