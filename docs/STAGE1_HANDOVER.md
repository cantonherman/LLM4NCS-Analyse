# NCSolver 3.7.3 LDL^T SMO 外部协同开发交接单（Stage 1 Handover Gate）

## 1. 集成形态与职责边界
- **开发验证形态**：外部动态库 `.so` 旁路插件（通过 `NCS_EXTERNAL_LDL_SMO` 环境变量或 `DirectSolver_SetExternalLdlSmo` 注册，导出符号 `ncs_ldl_external_smo`）。
- **最终落地形态**：源码级核心替换（`src/smo_*.hpp` 零外部依赖纯头文件核心，与 `src/ncs_ext_smo.cpp` 薄适配层物理分离，便于宿主零拷贝合入）。
- **调用替换点**：`SupernodalLDL` / `SymmetricOrdering::DoOrdering`（实数双精度对称不定 LDL^T 的 matching + ordering 路径）。
- **职责边界**：
  - **外部 SMO 负责**：自适应加权匹配与缩放（`scaleFactors`）、2x2 主元配对与对称模式补全（`patternPtr`/`patternIds`）、图约简与压缩、并行多级嵌套剖分与边界感知 Halo-AMD 重排（`perm`）、满足严格 DFS 后序的消元树构建（`parent`）、单块 `malloc` 结果打包、确定性模式支持（`ctx->deterministic`）。
  - **宿主保留**：结构空行检测与剔除、对称全图构造、严格结果校验（`ValidateSmoResult` / `NCS_LDL_SMO_STRICT`）、超节点松弛与融合、数值分解、回代与迭代精化、结果块释放（`free()`）。

## 2. 数据契约与 ABI 约定
- 契约头文件：`NcsLdlSmoExport.h`、`NcsLdlRetcode.h`（`NCS_LDL_SMO_MAGIC = 0x4E434C32u`，`NCS_LDL_SMO_VERSION = 1u`）。
- 关键隐式不变量（Day 1 实测确认）：
  1. `perm[k] = oldNode` 必须是 `[0, n)` 双射。
  2. `parent[i]` 不仅要满足 `i < parent[i] <= n`，还必须与 `perm` 构成消元树的**严格 DFS 后序（post-order）**（每棵子树在编号空间连续），否则下游超节点分解将发生调度死锁。
  3. `pattern` 必须是严格升序、严格对称且包含 `symmetrize(P * A * P^T)` 的超集；2x2 主元对需做邻居并集补全。
  4. `NcsLdlSmoContext::reserved[5]` 严格禁读禁写。
  5. `NcsLdlSmoResult` 必须由单次 C `malloc` 分配，结构体位于起始地址（`_mem == (void*)result`），各数组按声明顺序 8 字节对齐排布。

## 3. 目标构建与硬件画像（Target Profile）
- **C++ 标准**：`C++17`（零第三方库依赖，不依赖 OpenMP 运行时以规避冲突）
- **最低编译器**：`g++ 10.3.1`（开发机 `g++ 15.2.0`）
- **宿主编译选项**：`-std=c++17 -O2 -Wall -Wextra -Werror`（同步验证 `-O3`）
- **目标硬件**：
  - 开发机：`x86_64` AMD EPYC 9T24（32C/64T，1 NUMA，250 GB RAM）
  - 内部目标机：`aarch64`（160 核，4 NUMA，502 GB RAM，`-march=armv8-a`）

## 4. 验收协议
- **正确性**：通过 `NCS_LDL_SMO_STRICT=1` 校验、合法双射/后序/对称超集校验、边界算例（空行、非连通图、孤立点、极小矩阵、全零对角、病态/高密度行）、确定性逐位一致、下游求解残差与原生同量级或更优。
- **核心性能与质量口径（重点关注高质量分析带来的分解与回代加速）**：
  - `Analyze` 耗时、`Factorize` 耗时、`BackSolve` 耗时
  - 端到端 1x 耗时（`Ana + Fact + Solve`）与多轮摊薄耗时（`Ana + 5x(Fact + Solve)`、`Ana + 10x(Fact + Solve)`）
  - 重排质量：`factorNnz`、`numFlops`、`nSupernodes`、`supTreeHeight`、`numPerturbPivots`、`irSteps`、相对残差与内存峰值（`VmHWM`）。
