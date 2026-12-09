# 版本变更日志（Changelog）— 外部 LDL^T SMO 模块

## v2.1 (2026-12-09) — LP/NLP/OPF 优化 KKT 矩阵专项升级
### 新增与优化
- **前置对称 Ruiz 均衡（`smo_matching.hpp`）**：在构造 MC64 对数代价矩阵*之前*运行 8 轮并行对称 Ruiz 均衡，使行范数均一化且代价矩阵严格对称（$c(i,j)=c(j,i)$），确保 MC64 长圈同样保持精确 $|A_{\text{scaled}}(i,j)| \approx 1.0$；同步增加稠密枢纽无穷范数限幅，以及针对障碍正则化内点法 KKT（`zero_diag == 0` 但存在大量弱对角元或 $>10^4$ 动态范围）的零 2×2 填充 Ruiz 均衡快路径。
- **残余零对角孤点补配对（`smo_matching.hpp`）**：对 MC64 奇圈分解后残余的未配对零对角行（如非凸 QP `ncvxqp7`），自动检索最强可用 1×1 邻接节点进行补配对（`ncvxqp7` 扰动从 `55` 降至 `4`，残差改善 16 个数量级）。
- **DIAG-FIRST ZN 配对与仅 ZZ 单向低到高 2×2 超节点提升（`smo_driver.hpp`）**：彻底消除传统全块并集 2×2 模式补全带来的 1.7×–3.1× 填充膨胀！对 ZN 对（健康对角 + 零对角）严格将健康对角排前，使 Schur 补自动稳定伙伴且零模式膨胀（`patRat = 1.00×`）；仅对双零/极弱对角 ZZ 对执行高度优先 + 严格对称的低到高提升，无条件保证 `(hi, lo)` 构成精确 2 列基本超节点；并在 DFS 后序中强制 2×2 伙伴排作末子节点。大幅削减 `TSOPF_FS_b300_c3`（`nnzL` -36%、FLOPs -56%、0 扰动）、`HTC_336`（`nnzL` -73%、FLOPs -80%、0 扰动）、`ncvxqp7`（`nnzL` -31%）、`aug3dcqp`（`nnzL` -39%）填充，并彻底恢复 `blockqp1` 并行树高（`sup_height 1002 -> 5`，分解 2.6×、回代 12× 提速）。
- **后置前沿感知 1 度松弛变量吸收（`smo_preprocess.hpp`、`smo_driver.hpp`）**：针对含大量一对一 1 度边界松弛变量的障碍正则化 LP/NLP KKT（`c-64/67/70/71/72/73/c-big`），在多级剖分后仅当核心父节点位于低前沿区域（`upperCoreDeg <= 8`）时紧邻其后吸收，将超节点数 `n_sup` 压降 2.4×–5.8× 同时保住顶层大分隔子低 FLOPs 优势。
- **新增 2 项优化 KKT 专项单元测试（`tests/test_smo_unit.cpp`）**：`zz_kkt_dense_hubs_806`（类 TSOPF 双零对角 + 稠密耦合行）与 `ipm_kkt_deg1_slacks_1152`（类 `c-73`/`c-big` 障碍正则化 + 1 度松弛变量），全部 10 项测试通过 `-O2 -Werror` 与 `ASan+UBSan` 双重验证。

### 修复
- **`ScopedThreadPool` 生命周期竞态与 OpenMP 绑核退化修复（`smo_types.hpp`）**：用 `std::shared_ptr<BatchState>` 与 `pendingHelpers` 屏障替代栈引用捕获（`rail_20209` 10/10 压测零崩溃）；并在 `OMP_PROC_BIND=close OMP_PLACES=cores` 下自动扩宽工作线程至 NUMA 本地核窗口（`cfd1` 分析阶段提速 3.78× 恢复）。

---

## v2.0 (2026-12-09) — 高质量并行 SMO 正式版
### 新增与优化
- **保划分多级 V-Cycle 精修（`RefineBisectionVCycle`）**：在嵌套剖分前两层执行 KaHIP 风格约束再粗化与反粗化精修，单调不增分隔子权重，显著降低 3D 问题浮点量（`nlpkkt80`、`CurlCurl_3`、`Flan_1565`）。
- **连通前沿精确 Halo-MD（`OrderLeafHaloMD(..., connectedMode=true)`）**：约束小叶子子问题沿单一连通前沿生长，将超节点碎片削减 2×–3×，解决鞍点问题超节点内 Bunch-Kaufman 主元饥饿（`mario002`/`darcy003` 残差从 `6.8e-3` 改善至 `1.9e-12`）。
- **宽带流边预算保护与高平均度快路径**：限制 Dinic 宽带流上限为 25 万边并按平均度缩放 FM 负增益预算（`mouse_gene` 分析从 36s 降至 ~16s，保留 1.34×–1.73× 分解回代加速）。
- **超大规模亏秩图 MC64 保护**：为 >200 万行亏秩图（`GAP-road`）加入 Dijkstra 总松弛与单行搜索深度预算上限。

### 变更
- 统一叶子停止阈值（1×1：`leafN=40, leafW=52`；2×2：`leafW=56`）与平衡 2 度链块长（`B=16`），保留不规则 3D 团簇平衡度 `maxImbal=0.58`。

---

## v1.1 (2026-12-09) — 多级剖分质量提升、精确 MC64 对偶更新与链分块
### 修复
- **MC64 对偶更新顺序缺陷**：将 Duff-Koster 对偶变量更新严格移至增广路径修改 `colToRow` 之前，在 `mario002`/`nlpkkt80` 上实现精确 `maxScaled = 1.000`、`zeroDiagUnpaired = 0`。
- **高平均度图过度粗化坍塌**：加入密度保护粗化停止条件（`n <= 1500` 时 `dens > 0.12` 停止）与严格平衡过滤，彻底修复 `Ga19As19H42`/`Si41Ge41H72`/`mouse_gene` 分隔子退化。
- **`CurlCurl` 对角阈值收紧**：将 MC64 触发阈值从 `1e-8` 收紧至 `1e-13 * rowMax`。

### 新增
- 直接顶点分隔子生长（`GrowVertexSeparatorDirect`）、单向扫面平整 FM（`RefineVertexSeparator1Sided`）、扩展宽带 Dinic 流（`maxBandSize=24000`）、平衡二叉树 2 度链约简及大分隔子递归嵌套剖分（`cntS > 400`）。

---

## v1.0 (2026-12-08) — 初始零依赖并行 C++17 SMO 架构
- 完成 5 个零依赖 C++17 核心头文件与薄 `.so` 适配层物理分离、自适应 MC64/Ruiz 匹配缩放、稠密枢纽隔离/1度2度约简/孪生压缩、多级 SHEM 嵌套剖分 + Dinic 最小点覆盖 + 双向 FM + Halo-MD + Liu 后序消去树、独立单元测试与可移植 CLI 压测框架。
