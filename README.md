# NCSolver 3.7.3+ 外部高性能 LDL^T SMO 模块

本模块是一个**零外部依赖、严格 C++17（`-Wall -Wextra -Werror`）、支持位精确确定性、跨架构（`x86_64` 与 `aarch64`）**的符号匹配与重排（Symbolic Matching & Ordering, SMO）引擎，完整实现 NCSolver 3.7.3 的 `NcsLdlSmoExport.h` ABI 契约。

工程采用**核心算法与旁路适配层物理分离**设计：纯头文件算法核心（`src/smo_*.hpp`）可直接零拷贝合入宿主求解器源码树；薄封装 `.so` 入口（`src/ncs_ext_smo.cpp`）仅用于外部独立验证与旁路接入。设计目标优先聚焦**高质量分析带来的下游数值分解（`Factorize`）、回代（`BackSolve`）以及“一次分析、多次分解回代”摊薄场景的端到端加速**（特别是 LP/NLP/QP/OPF 等优化问题 KKT 矩阵），同时显著加快符号分析阶段本身。

---

## 架构与仓库目录结构

```text
.
├── README.md                          # 构建、验证与源码级集成指南
├── CHANGELOG.md                       # 版本演进记录（v1.0 -> v1.1 -> v2.0 -> v2.1）
├── VERSION                            # 当前发布版本标签（v2.1）
├── build.sh                           # 严格 C++17（-Wall -Wextra -Werror）动态库构建脚本
├── src/                               # 核心交付源码（零第三方依赖）
│   ├── smo_types.hpp                  # [核心] WeightedGraph、确定性 SplitMix64、亲和性感知 C++17 线程池
│   ├── smo_matching.hpp               # [核心] 前置对称 Ruiz 均衡、MC64 匹配、稠密行限幅、零对角补配对
│   ├── smo_preprocess.hpp             # [核心] 稠密枢纽隔离、1 度剥离、平衡 2 度链约简、精确孪生压缩
│   ├── smo_ordering.hpp               # [核心] 并行多级嵌套剖分 + V-Cycle + 双向/单向 FM + Dinic 流 + 连通前沿 Halo-MD
│   ├── smo_driver.hpp                 # [核心] DIAG-FIRST ZN / 仅 ZZ 低到高提升、后置 1 度吸收、Liu 后序消去树
│   ├── ncs_ext_smo.cpp                # [适配层] 薄 C ABI 入口（ncs_ldl_external_smo）与单块 malloc 打包
│   └── exports.map                    # 链接器符号导出表（仅导出 ncs_ldl_external_smo）
├── tests/
│   └── test_smo_unit.cpp              # 独立单元测试与严格 ABI 契约验证（10 项：边界 + 优化 KKT + 确定性）
├── bench/
│   ├── benchmark_smo.cpp              # 可移植 CLI 端到端压测程序（无硬编码路径）
│   ├── run_smo_bench.py               # 支持 "名称 路径" 清单的多矩阵编排脚本
│   └── mtx_reader.hpp                 # 并行 MatrixMarket（.mtx / .mtx.gz）上三角 CSR 读取器
├── docs/
│   ├── STAGE1_HANDOVER.md             # Stage 1 交接单与 ABI 隐式不变量规范
│   └── EXPERIMENT_LOG.md              # 迭代研发、结构诊断与消融实验日志
├── logs/                              # 独占节点基准原始 CSV 数据（LDL30 + OPT_KKT_32 + 扩展性）
├── scripts/
│   └── make_release_bundle.sh         # 离线分发清单（RELEASE_MANIFEST.md）与 SHA-256 生成脚本
└── releases/
    └── v2.1/                          # 离线交付目录（REPORT.md、RELEASE_MANIFEST.md、SHA256SUMS）
```

---

## 核心算法亮点（v2.1）

1. **前置均衡对称 MC64 匹配与障碍正则化 KKT 缩放（`smo_matching.hpp`）**
   - 自动识别 4 类矩阵形态：健康对角矩阵（快路径跳过多余 2×2 填充）、障碍正则化内点法 KKT 矩阵（如 `c-64..c-big`，零 2×2 开销并行对称 Ruiz 均衡）、仅稠密耦合行零对角 KKT（如 `boyd1`）、稀疏鞍点/OPF KKT（先运行 8 轮前置对称 Ruiz 均衡使 MC64 代价矩阵严格对称 $c(i,j)=c(j,i)$，保证长圈同样满足 $|A_{\text{scaled}}(i,j)| \approx 1.0$；辅以稠密枢纽无穷范数限幅、精确 Duff-Koster 对偶更新、Duff-Pralet 2×2 圈分解及残余零对角孤点补配对）。
2. **精确图约简与后置前沿感知 1 度松弛变量吸收（`smo_preprocess.hpp`、`smo_driver.hpp`）**
   - **稠密枢纽 / 箭头行隔离**：将全局耦合约束行（`boyd1`、`boyd2`、`blockqp1`、`c-73`、`TSOPF`）隔离至消去树根部，同时避免误伤高平均度 3D 网格。
   - **后置前沿感知 1 度松弛吸收**：针对障碍正则化 LP/NLP KKT 中大量一对一挂接在核心变量上的 1 度边界松弛变量（如 `c-73` 含 82,429 个），在多级剖分阶段暂存，剖分完成后仅当父节点位于低前沿区域（`upperCoreDeg <= 8`）时在其后紧邻吸收，直接将超节点数 `n_sup` 压降 **2.4×–5.8×**，同时不增加顶层大分隔子的 FLOPs。
   - **平衡二叉树 2 度链约简（`B=16`）**：以 16 列叶子块为底的平衡二叉树消除细分路径（`Spielman_k*`、`GAP-road`、`G3_circuit`），同时规避 `relaxSupernodes=2` 导致的稠密零块膨胀与单列超节点碎片化。
   - **精确闭邻域孪生压缩**：双哈希初筛 + 精确邻接表核验，无损合并多自由度 FEM 不可区分节点（`Cube_Coup`/`Long_Coup` 4×、`Flan_1565` 3×、`bcsstk17` 2.1×）。
3. **高质量并行多级嵌套剖分（`smo_ordering.hpp`）**
   - **密度保护型 SHEM 粗化**：防止高平均度 3D DFT / 生物图（`Ga*`、`Si*`、`mouse_gene`）过度粗化成稠密团。
   - **双策略初始顶点分隔子**：融合多起点 GGGP + 精确二分图最小权点覆盖（Dinic 最大流）与直接顶点分隔子生长（`GrowVertexSeparatorDirect`），严格执行平衡度过滤。
   - **三阶段分隔子精细化**：双向 FM + 单向扫面平整 FM + Ashcraft-Liu 三层宽带精确最小点割（Dinic 最大流，带边预算保护）。
   - **顶层并行多试验 + 保划分 V-Cycle**：顶层并行评估最多 8 组独立剖分，并在前两层执行 KaHIP 风格保划分 V-Cycle 精修（单调不增分隔子权重）。
   - **连通前沿边界感知精确 Halo-MD**：兼顾外环分隔子最小填充与叶子内部单连通前沿生长，将超节点碎片削减 2×–3×，同步提升 BLAS-3 面板宽度与超节点内 Bunch-Kaufman 主元稳定性。
4. **DIAG-FIRST ZN 配对、仅 ZZ 单向低到高提升与严格后序（`smo_driver.hpp`）**
   - 彻底消除传统全块并集 2×2 模式补全带来的 1.7×–3.1× 填充膨胀：ZN 对将健康对角元排前（零模式膨胀，`patRat = 1.00×`）；仅对真正双零/极弱对角 ZZ 对执行严格对称的低到高提升，数学上确保形成精确 2 列基本超节点。
   - Liu 路径压缩消去树 + 按子树规模排序的迭代 DFS 后序（强制 2×2 伙伴排作末子节点），无条件保证严格连续 DFS 后序与 2×2 紧邻不变量。
   - 零 `NcsLdlSmoContext::reserved[]` 访问、单次 C `malloc()` 8 字节对齐快照打包、位精确确定性输出、以及兼容 `OMP_PROC_BIND=close` 的亲和性感知 `ScopedThreadPool`。

---

## 构建与验证指南

### 1. 构建外部动态库（严格 C++17，零警告）
```bash
# 宿主基线（-O2）与发布优化（-O3）
NCS_ROOT=/path/to/NCSolver.3.7.3 OPT_LEVEL=O2 ./build.sh
NCS_ROOT=/path/to/NCSolver.3.7.3 OPT_LEVEL=O3 ./build.sh
```

### 2. 构建并运行独立单元测试（含 ASan/UBSan 内存安全自检）
```bash
g++ -std=c++17 -O2 -Wall -Wextra -Werror -pthread \
    -Isrc -I"${NCS_ROOT}/include" \
    tests/test_smo_unit.cpp -o tests/test_smo_unit
./tests/test_smo_unit

# 可选：AddressSanitizer + UndefinedBehaviorSanitizer 自检
g++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra -Werror -pthread \
    -Isrc -I"${NCS_ROOT}/include" \
    tests/test_smo_unit.cpp -o /tmp/test_smo_unit_asan
/tmp/test_smo_unit_asan
```

### 3. 构建并运行可移植端到端基准套件
```bash
g++ -std=c++17 -O3 -Wall -Wextra -Werror -pthread -fopenmp \
    -I/path/to/openmpi/include -I"${NCS_ROOT}/include" -Ibench \
    bench/benchmark_smo.cpp \
    -L"${NCS_ROOT}/lib" -L/path/to/openmpi/lib \
    -Wl,-rpath,"${NCS_ROOT}/lib":/path/to/openmpi/lib \
    -lNCSolver -lmpi -ldl -lz -o bench/benchmark_smo

# 单矩阵验证（严格 ABI 校验 + 确定性双跑比对）
NCS_LICENSE_PATH=/path/to/NCS.lic ./bench/benchmark_smo \
    --matrix /path/to/matrix.mtx.gz --name my_mat \
    --so ./libncs_ext_smo.so --threads 16 --fact_rounds 1 --solve_rounds 3 \
    --iter_ref 2 --strict 1 --det_check 1 --header 1

# 矩阵清单批量压测（每行 "名称 路径"）
NCS_LICENSE_PATH=/path/to/NCS.lic python3 bench/run_smo_bench.py \
    --bin ./bench/benchmark_smo --matrix_list /path/to/matrices.txt \
    --so ./libncs_ext_smo.so --threads 16 --strict 1 --det_check 1 \
    --out logs/custom_run.csv
```

### 宿主源码级集成指引（Stage 3）
仅需将 `src/` 下 5 个零依赖核心头文件（`smo_types.hpp`、`smo_matching.hpp`、`smo_preprocess.hpp`、`smo_ordering.hpp`、`smo_driver.hpp`）直接拷入宿主求解器源码目录（如 `src/ncs/linear/direct/supernodal/extsmo/`），直接调用 `ncs_ext_smo::RunExternalSmo(input, out, ctx)` 即可，无需动态库加载器或 `ncs_ext_smo.cpp`。
