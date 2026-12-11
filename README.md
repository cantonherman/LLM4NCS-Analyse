# NCSolver 3.7.3+ 外部高性能 LDL^T SMO 模块（v2.2）

本模块是一个**零外部依赖、严格 C++17（`-Wall -Wextra -Werror`）、零 `std::memset` / 零 `std::getenv` / 零 `reserved[]` 访问、支持位精确确定性、跨架构（`x86_64` 与 `aarch64`）**的符号匹配与重排（Symbolic Matching & Ordering, SMO）引擎，完整实现 NCSolver 3.7.3 的 `NcsLdlSmoExport.h` ABI 契约。

工程采用**纯零拷贝核心算法与 C ABI 旁路打包物理分离**设计：
- **源码级零拷贝核心入口**：`ncs_ext_smo::RunSmoCore(const SmoInputView&, const SmoOptions&, SmoCoreResult&)` 直接将结果（含 `perm`、`invPerm`、`parent`、`scaleFactors`、`patternPtr`、`patternIds`）写入宿主可见的 `SmoCoreResult`，彻底消除双次 pattern 拷贝与逆置换重复计算；
- **外部 `.so` 旁路打包入口**：`ncs_ext_smo::PackSmoResultToAbi`（使用 placement `new (block) NcsLdlSmoResult{}`，零 `std::memset`）与 `ncs_ext_smo::RunExternalSmo` 专用于动态库外部验证，链接器仅导出 `ncs_ldl_external_smo` 单符号；
- **全显式参数结构**：所有算法与并行开关统一收敛于 `struct SmoOptions`（带完整默认值），核心头文件**不读取任何进程环境变量**。

---

## 核心成效总览（v2.2 vs 原生基线，16 线程，独占 `AMD EPYC 9T24`，`perturbMagOption=12`）

| 测试子集 | 对比对象 | 矩阵数 | Analyze | Factorize | BackSolve | 总耗时 (1×) | Amort5 | Amort10 | 因子非零数 | 超节点数 (原生/v2.2) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **全量 69 矩阵**（与 Issue #1 完整对齐） | **vs 原生 METIS** | 69 | **1.69×** | **1.05×** | **1.18×** | **1.53×** | **1.36×** | **1.28×** | 0.92× | **1.08×** |
| **全量 69 矩阵**（跳过 `HTC_336_4438` SCOTCH 卡死） | **vs 原生 SCOTCH** | 68 | **1.74×** | **1.41×** | **1.37×** | **1.79×** | **1.67×** | **1.60×** | **1.61×** | 0.59× |
| **优化 KKT 专题 36 矩阵**（`OPT_KKT` + `nlpkkt120`） | **vs 原生 METIS** | 36 | **1.68×** | 0.98× | **1.09×** | **1.54×** | **1.34×** | **1.24×** | 0.97× | 0.96× |
| **优化 KKT 专题 36 矩阵** | **vs 原生 SCOTCH** | 35 | **2.14×** | **1.48×** | **1.68×** | **2.33×** | **2.11×** | **1.97×** | **1.63×** | 0.56× |
| **精简默认集 52 矩阵**（`default_opt_guard.txt`） | **vs 原生 METIS** | 52 | **1.53×** | 0.96× | **1.10×** | **1.43×** | **1.27×** | **1.20×** | 0.96× | 0.98× |
| **精简默认集 52 矩阵** | **vs 原生 SCOTCH** | 51 | **1.71×** | **1.32×** | **1.43×** | **1.80×** | **1.67×** | **1.59×** | **1.56×** | 0.58× |

> 相比 v2.1（Stage 3 内部报告中 16 线程对比 METIS 回代 `0.98×`、15 个矩阵回代 `< 0.80×`），v2.2 将全量 69 矩阵回代几何平均跃升至 **`1.18×`**，15 个回退矩阵全部实现 **`perturb_pivots = 0, ir_steps = 0`**，回代 `< 0.80×` 的矩阵数从 **15 个压降至仅 1 个**；全部 13/15 个平面/网络/电路/网格图填充反超 METIS；最大后向误差 $\eta_\infty = 3.39\times 10^{-5} <$ 原生 METIS（$3.71\times 10^{-5}$）；确定性双跑 `50/50` 全过。

---

## 仓库目录结构

```text
.
├── README.md                              # 构建、验证、SmoOptions 契约与源码级零拷贝集成指南
├── CHANGELOG.md                           # 版本演进记录（v1.0 -> v1.1 -> v2.0 -> v2.1 -> v2.2）
├── VERSION                                # 当前发布版本标签（v2.2）
├── build.sh                               # 严格 C++17（-Wall -Wextra -Werror）动态库构建脚本
├── src/                                   # 核心交付源码（零第三方依赖、零 memset、零 getenv）
│   ├── smo_types.hpp                      # [核心] SmoInputView、SmoOptions、SmoCoreResult、WeightedGraph、ScopedThreadPool
│   ├── smo_matching.hpp                   # [核心] 自适应前置 Ruiz + 对称 MC64、IPM 弱对角触发、定向总线枢纽缩放、精确剪枝
│   ├── smo_preprocess.hpp                 # [核心] 稠密枢纽隔离、1 度剥离/弱松弛保留、平衡 2 度链约简、精确孪生压缩
│   ├── smo_ordering.hpp                   # [核心] 并行多级 ND + 边割 FM + Dinic 宽带流 + V-Cycle + 软前沿亲和 Halo-MD
│   ├── smo_driver.hpp                     # [核心] RunSmoCore（零拷贝）+ 矩阵级一致 ZZ/ZN 2×2 提升 + Liu 后序 + PackSmoResultToAbi
│   ├── ncs_ext_smo.cpp                    # [适配层] 薄 C ABI 入口（ncs_ldl_external_smo）
│   └── exports.map                        # 链接器符号导出表（仅导出 ncs_ldl_external_smo）
├── tests/
│   └── test_smo_unit.cpp                  # 10 项独立单元测试（含 RunSmoCore 零拷贝位精确、invPerm、严格后序与 KKT 专项）
├── bench/
│   ├── benchmark_smo.cpp                  # 可移植 CLI 压测程序（默认 --perturb_mag 12 --iter_ref 2 --det_par 1，含重复波动与 η∞）
│   ├── run_smo_bench.py                   # 支持 "名称 路径" 清单的多矩阵编排脚本（默认 --perturb_mag 12）
│   ├── mtx_reader.hpp                     # MatrixMarket（.mtx / .mtx.gz）上三角 CSR 读取器
│   └── lists/
│       ├── default_opt_guard.txt          # 推荐默认精简集（52 矩阵：35 优化 KKT + 17 高性价比防劣化哨兵，~5 分钟/轮）
│       └── all69.txt                      # Stage 3 完整 69 矩阵归档清单（含超大非优化矩阵与 nlpkkt120）
├── docs/
│   ├── STAGE1_HANDOVER.md                 # Stage 1 交接单与 ABI 隐式不变量规范
│   ├── STAGE3_FEEDBACK_v2.1.md            # GitHub Issue #1 内部集成测试反馈归档
│   └── EXPERIMENT_LOG.md                  # 迭代研发、结构诊断与受控消融日志（含 v2.2 全程消融）
├── scripts/
│   └── make_release_bundle.sh             # 离线发布清单（RELEASE_MANIFEST.md）与 SHA-256 校验脚本
└── releases/
    ├── v2.1/                              # v2.1 历史交付归档
    └── v2.2/                              # v2.2 交付目录（REPORT.md、RELEASE_MANIFEST.md、SHA256SUMS）
```

---

## 核心算法亮点（v2.2 新增与演进）

1. **内点法弱对角 MC64 触发、定向总线枢纽缩放与精简配对（`smo_matching.hpp`）**
   - 当全对角非零（`zeroDiagCnt == 0`）但存在超过 `mc64MinWeakFrac = 1.5%` 的极弱对角行（$|A_{ii}| < 10^{-8}\|A_{i,:}\|_\infty$）时，自动进入前置 Ruiz 均衡 + 对称 MC64 匹配与对偶缩放路径，彻底消除 `c-64/70/71/72/73b/c-big` 等后期内点法 KKT 的扰动主元（`51..806 -> 0`）；同时通过 `ipmPairSkipDiag = 5e-8` 过滤健康对角元并保持 `c-67`/`c-73`（`< 1%` 弱行）与 `boyd1`（零对角仅在稠密枢纽上）留在零膨胀 Ruiz 快路径。
   - 针对纯鞍点 OPF 矩阵（`zeroDiagFrac >= 50%`）且稠密枢纽紧凑（`<= 32` 个、非零对角、边数 `<= 1M`、无大规模 1 度叶，如 `TSOPF_FS_b39_c30`），将总线枢纽纳入 MC64 对偶缩放以消除扰动（`prt: 2 -> 0`），同时严格保护 `boyd2`、`HTC_336_*`、`cond-mat-2005`、`TSOPF_FS_b300_*` 的稠密枢纽隔离。
   - 引入 Karp-Sipser 度序预热与精确 Hall 亏格 `deadCol` 剪枝及 Step 7 弱对角孤点补配对。
2. **严格大对角元排前 + 矩阵级一致 ZZ/ZN 2×2 超节点提升（`smo_driver.hpp`）**
   - 所有 2×2 配对强制将严格更大的缩放对角元排在首位（杜绝把 `0.0` 排在非零弱对角元前导致 `brainpc2`/`TSOPF_FS_b300_c2` 扰动）。
   - 发现并确立**矩阵级一致 ZZ 模式不变量**：高平均度密集总线鞍点 KKT（`avgDeg >= 80` 且重度 2×2）统一对 ZZ 对采用对称并集（`mode = 2`），高比例纯双零 OPF（`zeroDiagFrac >= 70%`）对小度 ZZ（`hiD <= 32`）采用 `mode = 2`，其余所有 ZZ 与 ZN 对统一采用严格对称的非对称低到高提升（`mode = 1`），一举同时实现 15/15 回退矩阵 **0 扰动、0 精化、低超节点碎片**，且彻底规避全块并集导致的 `ncvxqp3/7`/`HTC_336`/`TSOPF_b162` 填充膨胀。
   - Post-ND 1 度弱松弛吸收阈值上调至 `frontMaxAbsorb = 14`，恢复 `c-73` 的 3.19× 回代优势（`n_sup: 40,847 -> 8,754`），同时按 `match.hasWeakSlacks` 门控避免 `1138_bus` 填充膨胀。
3. **高质量多级嵌套剖分与软前沿亲和 Halo-MD（`smo_ordering.hpp`）**
   - 在二分图最小权点覆盖前新增双向**边割 FM 预精修**（`RefineEdgeBisectionFM`），并扩展中间层宽带 Dinic 流（`wideFlowAllDepths`）与稀疏图中间层双试验（`deepTrials = 2`），使 `fl2010`、`ca2010`、`tx2010`、`pa2010`、`ecology1`、`G3_circuit`、`thermal2`、`finan512`、`kkt_power`、`mario002`、`darcy003`、`ex9`、`rail_20209` 等 13/15 个网络/平面/电路/网格矩阵的 `factor_nnz` 全面反超原生 METIS。
   - 用**软前沿亲和度加权 Halo-MD**（`softFrontBonus`）替代硬连通约束，并对 `1×1` 图（`leafN=56, leafW=72, softFrontBonus=4, maxImbal=0.58`）与重度 `2×2` KKT（`leafN>=100, leafW>=120, softFrontBonus<=2, maxImbal=0.55`）区分叶子尺度与平衡度，兼顾低填充、紧超节点与 2×2 Bunch-Kaufman 主元稳定性。
   - 小图免线程池开销（`n < 4096 && nnz < 150000` 单线程直通）、稠密近团早停与 `subS` 三路并行显著压降 `1138_bus`（`1.94ms` 反超 METIS/SCOTCH）、`Si41Ge41H72`（`5.76s` 反超 METIS/SCOTCH）、`mouse_gene`（-34%）与 `cond-mat-2005`（-34%）的分析耗时。

---

## `SmoOptions` 显式配置参数与默认值（`src/smo_types.hpp`）

核心头文件**完全不调用 `std::getenv`**，全部参数均通过 `SmoOptions` 显式传入：

| 参数字段 | 类型 | 默认值 | 作用说明 |
|---|---|---|---|
| `numThreads` | `int32_t` | `1` | 并行工作线程数（`RunExternalSmo` 从 `ctx->numThreads` 填充） |
| `deterministic` | `bool` | `true` | 确定性模式开关（始终采用确定性 SplitMix64 种子与有序归约） |
| `mc64WeakDiagRatio` | `double` | `1e-8` | `z0==0` 内点法 KKT 触发 MC64 的弱对角比值阈值 |
| `mc64MinWeakFrac` | `double` | `0.015` | `z0==0` 矩阵触发 MC64 所需的最低弱对角行占比（1.5%） |
| `ipmPairSkipDiag` | `double` | `5e-8` | `z0==0` 内点法 KKT 跳过健康对角 2×2 配对的缩放对角阈值 |
| `znHealthyDiagThresh` | `double` | `0.05` | 区分 ZZ（双弱/双零）与 ZN（健-弱）对的缩放对角阈值 |
| `znSymLowDegCap` | `int32_t` | `32` | 纯双零 OPF（`zeroDiagFrac >= 70%`）小度 ZZ 对称融合上限 |
| `zzSymMinAvgDeg` | `double` | `80.0` | 高平均度密集总线 KKT 启用全 ZZ 对称融合的阈值 |
| `znLiftMaxDeg` | `int32_t` | `512` | ZN 对非对称低到高超节点提升的低侧度数上限（`0` 关闭） |
| `chainLeafChunk` | `int32_t` | `16` | 2 度细分链平衡二叉树叶子块长 |
| `frontMaxAbsorb` | `int32_t` | `14` | Post-ND 1 度弱松弛变量吸收的最大上三角核心度 |
| `leafN` / `leafW` | `int32_t` / `int64_t` | `56` / `72` | 1×1 图 ND 叶子停止点数/权和（重度 2×2 KKT 自动放宽至 `>=100` / `>=120`） |
| `softFrontBonus` | `int32_t` | `4` | Halo-MD 活跃前沿软亲和度加分（重度 2×2 限幅 `<=2`） |
| `maxTrials0` / `deepTrials` | `int32_t` | `8` / `2` | 顶层并行最大试验次数 / 稀疏图中间层试验次数 |
| `enableVCycle` | `bool` | `true` | 顶两层保划分 V-Cycle 精修开关 |
| `wideFlowAllDepths` | `bool` | `true` | 中间层小分隔子 Dinic 宽带最小点割开关 |
| `edgeFmBeforeCover` | `bool` | `true` | 二分图最小点覆盖前的 2-way 边割 FM 预精修开关 |
| `maxImbal` | `double` | `0.58` | 1×1 图分隔子精修最大偏斜比（重度 2×2 KKT 固定 `0.55`） |

---

## 构建、验证与运行指南

### 1. 构建外部动态库（严格 C++17，`-O2` 与 `-O3` 均零警告）
```bash
NCS_ROOT=/path/to/NCSolver.3.7.3 OPT_LEVEL=O2 ./build.sh
NCS_ROOT=/path/to/NCSolver.3.7.3 OPT_LEVEL=O3 ./build.sh
# 核验符号导出（仅导出 ncs_ldl_external_smo 单符号）
nm -D --defined-only libncs_ext_smo.so
```

### 2. 构建并运行独立单元测试（含零拷贝 `RunSmoCore` 与 ASan/UBSan 内存安全自检）
```bash
g++ -std=c++17 -O2 -Wall -Wextra -Werror -pthread \
    -Isrc -I"${NCS_ROOT}/include" \
    tests/test_smo_unit.cpp -o tests/test_smo_unit
./tests/test_smo_unit

# AddressSanitizer + UndefinedBehaviorSanitizer 自检
g++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra -Werror -pthread \
    -Isrc -I"${NCS_ROOT}/include" \
    tests/test_smo_unit.cpp -o /tmp/test_smo_unit_asan
/tmp/test_smo_unit_asan
```

### 3. 构建并运行可移植端到端基准套件（默认 `--perturb_mag 12 --iter_ref 2 --det_par 1`）
> 注意：NCSolver 头文件引用 `<mpi.h>`，请使用 `mpicxx` 构建，且切勿将旧版 `deps/` 放入 `LD_LIBRARY_PATH`（避免旧版 `libstdc++` 遮蔽系统标准库）。

```bash
mpicxx -std=c++17 -O3 -Wall -Wextra -Werror -pthread -fopenmp \
    -I"${NCS_ROOT}/include" -Ibench \
    bench/benchmark_smo.cpp \
    -L"${NCS_ROOT}/lib" -Wl,-rpath,"${NCS_ROOT}/lib" \
    -lNCSolver -ldl -lz -o bench/benchmark_smo

# 单矩阵验证（默认 perturb_mag=12, iter_ref=2, det_par=1，严格 ABI 校验 + 3 次重复中位数与波动 + 确定性双跑）
NCS_LICENSE_PATH=/path/to/NCS.lic ./bench/benchmark_smo \
    --matrix /path/to/matrix.mtx.gz --name my_mat \
    --so ./libncs_ext_smo.so --threads 16 --repeats 3 \
    --fact_rounds 1 --solve_rounds 1 --iter_ref 2 --perturb_mag 12 --det_par 1 \
    --strict 1 --det_check 1 --header 1

# 推荐默认精简集压测（52 矩阵：全部 35 优化 KKT + 17 高性价比防劣化哨兵，~5 分钟完成）
NCS_LICENSE_PATH=/path/to/NCS.lic python3 bench/run_smo_bench.py \
    --bin ./bench/benchmark_smo --matrix_list bench/lists/default_opt_guard.txt \
    --so ./libncs_ext_smo.so --threads 16 --repeats 3 --fact_rounds 1 --solve_rounds 1 \
    --iter_ref 2 --perturb_mag 12 --det_par 1 --strict 1 --det_check 1 \
    --out logs/v2.2_opt52.csv
```

---

## 宿主源码级零拷贝集成指引（Stage 3）

将 `src/` 下 5 个零依赖核心头文件（`smo_types.hpp`、`smo_matching.hpp`、`smo_preprocess.hpp`、`smo_ordering.hpp`、`smo_driver.hpp`）放入宿主求解器源码目录后，**直接调用零拷贝核心入口**即可（无需 `malloc` 打包、无需动态库加载器、且直接获取 `invPerm`）：

```cpp
#include "smo_driver.hpp"

ncs_ext_smo::SmoInputView view{n, nnz, ptr64, ids, val};
ncs_ext_smo::SmoOptions opts{};
opts.numThreads = numThreads;
opts.deterministic = deterministicParallel;

ncs_ext_smo::SmoCoreResult core;
int rc = ncs_ext_smo::RunSmoCore(view, opts, core);
if (rc == NCS_LDL_RETCODE_SUCCESS) {
    // 零拷贝直接移交/读取：
    //   core.perm         (perm[new] = old)
    //   core.invPerm      (invPerm[old] = new，已预计算无需适配层重算)
    //   core.parent       (严格 DFS 后序消去树)
    //   core.scaleFactors (原始下标空间正有限缩放因子)
    //   core.patternPtr / core.patternIds (已完成 2x2 补全的对称上/下全模式，可直接 std::move 接管)
}
```

如需构建外部 `.so` 旁路模块，则由 `src/ncs_ext_smo.cpp` 调用 `ncs_ext_smo::RunExternalSmo(input, out, ctx)`（内部依次调用 `RunSmoCore` 与 `PackSmoResultToAbi`）。
