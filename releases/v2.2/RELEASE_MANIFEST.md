# 发布清单（Release Manifest）— NCSolver 外部 LDL^T SMO (v2.2)

- **版本标签**：`v2.2`
- **Git 提交**：`7143fc4d33516878aec7e77467b484c470a3c58b`（`7143fc4`）
- **生成时间**：2026-12-11 13:09:40 UTC
- **编译契约**：`-std=c++17 -O2/-O3 -Wall -Wextra -Werror`（零警告、零第三方依赖、零 `std::memset`、零 `std::getenv`）
- **ABI 与零拷贝契约**：核心入口 `RunSmoCore(SmoInputView, SmoOptions, SmoCoreResult)`（零拷贝 + 直接输出 `invPerm`）与 C ABI 打包 `PackSmoResultToAbi`（placement `new`）物理分离；`NcsLdlSmoExport.h` v1（`NCS_LDL_SMO_MAGIC = 0x4E434C32`），零 `reserved[]` 访问

## 宿主源码级零拷贝集成文件（核心头文件）
- `src/smo_types.hpp`（含 `SmoInputView`、`SmoOptions` 默认值、`SmoCoreResult`）
- `src/smo_matching.hpp`
- `src/smo_preprocess.hpp`
- `src/smo_ordering.hpp`
- `src/smo_driver.hpp`（`RunSmoCore` + `PackSmoResultToAbi` + `RunExternalSmo`）

## 外部旁路适配层、验证与基准工具
- `src/ncs_ext_smo.cpp` 与 `src/exports.map`（仅导出 `ncs_ldl_external_smo` 单符号）
- `build.sh`
- `tests/test_smo_unit.cpp`
- `bench/benchmark_smo.cpp`、`bench/run_smo_bench.py`、`bench/mtx_reader.hpp`
- `bench/lists/default_opt_guard.txt`（默认 52 矩阵精简优化集）与 `bench/lists/all69.txt`（69 矩阵全量归档集）

## 离线完整性校验命令
```bash
sha256sum -c releases/v2.2/SHA256SUMS
```

## Git 提交历史快照
```text
7143fc4 v2.2: 响应 Stage 3 反馈（15 KKT 回代修复/平面图填充反超/零拷贝 RunSmoCore/零 memset 与 getenv）
 CHANGELOG.md                      |  65 ++++---
 README.md                         | 201 ++++++++++++++-------
 VERSION                           |   2 +-
 bench/benchmark_smo.cpp           | 264 ++++++++++++++++-----------
 bench/lists/all69.txt             |  69 ++++++++
 bench/lists/default_opt_guard.txt |  61 +++++++
 bench/run_smo_bench.py            |   9 +-
 docs/EXPERIMENT_LOG.md            |  31 ++++
 docs/STAGE3_FEEDBACK_v2.1.md      | 329 ++++++++++++++++++++++++++++++++++
 releases/GIT_HISTORY.md           |   2 +-
 releases/v2.2/RELEASE_MANIFEST.md |  97 ++++++++++
 releases/v2.2/REPORT.md           | 218 +++++++++++++++++++++++
 releases/v2.2/SHA256SUMS          |  14 ++
 scripts/make_release_bundle.sh    |  15 +-
 src/smo_driver.hpp                | 363 ++++++++++++++++++++++----------------
 src/smo_matching.hpp              | 116 +++++++++---
 src/smo_ordering.hpp              | 330 +++++++++++++++++++++++-----------
 src/smo_preprocess.hpp            |  23 +--
 src/smo_types.hpp                 |  50 ++++++
 tests/test_smo_unit.cpp           |  19 ++
 20 files changed, 1780 insertions(+), 498 deletions(-)
674a576 Docs: translate all v2.1 documentation and release manifest to Chinese
 CHANGELOG.md                      |  68 +++++++-----------
 README.md                         | 113 +++++++++++++++--------------
 docs/EXPERIMENT_LOG.md            |  91 ++++++++++++------------
 releases/GIT_HISTORY.md           |   4 +-
 releases/v2.1/RELEASE_MANIFEST.md |  38 ++++++----
 releases/v2.1/REPORT.md           | 146 ++++++++++++++++++--------------------
 scripts/make_release_bundle.sh    |  31 ++++----
 7 files changed, 246 insertions(+), 245 deletions(-)
28d7bc6 Add v2.1 release manifest, SHA256SUMS and git history snapshot
 releases/GIT_HISTORY.md           |  1 +
 releases/v2.1/RELEASE_MANIFEST.md | 82 +++++++++++++++++++++++++++++++++++++++
 releases/v2.1/SHA256SUMS          | 12 ++++++
 3 files changed, 95 insertions(+)
14119e4 Release v2.1: LP/NLP/OPF KKT-optimized zero-dep C++17 LDL^T SMO core
 .gitignore                                         |    6 +
 CHANGELOG.md                                       |   54 +
 README.md                                          |  104 +
 VERSION                                            |    1 +
 bench/benchmark_smo.cpp                            |  372 ++++
 bench/lists/dev14.txt                              |   14 +
 bench/lists/extra_sym.txt                          |   11 +
 bench/lists/large16.txt                            |   16 +
 bench/lists/ldl30.txt                              |   30 +
 bench/lists/opt_kkt.txt                            |   32 +
 bench/lists/opt_kkt_all33.txt                      |   33 +
 bench/lists/opt_kkt_dev.txt                        |   30 +
 bench/lists/opt_kkt_large2.txt                     |    2 +
 bench/mtx_reader.hpp                               |  191 ++
 bench/run_smo_bench.py                             |  110 ++
 build.sh                                           |   38 +
 docs/EXPERIMENT_LOG.md                             |   59 +
 docs/STAGE1_HANDOVER.md                            |   33 +
 logs/worker01/kkt_v21/dev30_ext_v21_16t.csv        |   31 +
 logs/worker01/kkt_v21/dev30_native_metis_16t.csv   |   31 +
 logs/worker01/kkt_v21/dev30_native_scotch_16t.csv  |   31 +
 logs/worker01/kkt_v21/large2_ext_v21_16t.csv       |    3 +
 logs/worker01/kkt_v21/large2_native_metis_16t.csv  |    3 +
 logs/worker01/kkt_v21/large2_native_scotch_16t.csv |    3 +
 logs/worker01/kkt_v21/scale5_ext_v21_32t.csv       |    6 +
 logs/worker01/kkt_v21/scale5_ext_v21_8t.csv        |    6 +
 logs/worker01/kkt_v21/scale5_metis_32t.csv         |    6 +
 logs/worker01/kkt_v21/scale5_metis_8t.csv          |    6 +
 logs/worker01/kkt_v21/scale5_scotch_32t.csv        |    6 +
 logs/worker01/kkt_v21/scale5_scotch_8t.csv         |    6 +
 logs/worker01/kkt_v21/xl1_ext_v21_16t.csv          |    2 +
 logs/worker01/ldl30/extra11_ext_v2_16t.csv         |   12 +
 logs/worker01/ldl30/extra11_native_16t.csv         |   12 +
 logs/worker01/ldl30/ldl30_ext_v2_16t.csv           |   31 +
 logs/worker01/ldl30/ldl30_native_16t.csv           |   31 +
 logs/worker01/ldl30/scale6_ext_v2_16t.csv          |    7 +
 logs/worker01/ldl30/scale6_ext_v2_32t.csv          |    7 +
 logs/worker01/ldl30/scale6_ext_v2_8t.csv           |    7 +
 logs/worker01/ldl30/scale6_native_16t.csv          |    7 +
 logs/worker01/ldl30/scale6_native_32t.csv          |    7 +
 logs/worker01/ldl30/scale6_native_8t.csv           |    7 +
 releases/v2.1/REPORT.md                            |  205 ++
 scripts/make_release_bundle.sh                     |   66 +
 src/exports.map                                    |    6 +
 src/ncs_ext_smo.cpp                                |   23 +
 src/smo_driver.hpp                                 |  443 +++++
 src/smo_matching.hpp                               |  623 ++++++
 src/smo_ordering.hpp                               | 1998 ++++++++++++++++++++
 src/smo_preprocess.hpp                             |  543 ++++++
 src/smo_types.hpp                                  |  253 +++
 tests/test_smo_unit.cpp                            |  347 ++++
 51 files changed, 5911 insertions(+)
```
