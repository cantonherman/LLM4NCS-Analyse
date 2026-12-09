# Release Manifest — NCSolver External LDL^T SMO (v2.1)

- **Version Tag**: `v2.1`
- **Git Commit**: `14119e4e26e96075e3f4b4b60be93543e3371cfb` (`14119e4`)
- **Generated At**: 2026-12-09 05:29:14 UTC
- **Build Contract**: `-std=c++17 -O2/-O3 -Wall -Wextra -Werror` (zero warnings, zero external dependencies)
- **ABI Contract**: `NcsLdlSmoExport.h` v1 (`NCS_LDL_SMO_MAGIC = 0x4E434C32`), zero `reserved[]` access

## Core Source-Integration Files (Zero-Copy Internal Drop-in)
- `src/smo_types.hpp`
- `src/smo_matching.hpp`
- `src/smo_preprocess.hpp`
- `src/smo_ordering.hpp`
- `src/smo_driver.hpp`

## External Bypass Adapter & Verification Files
- `src/ncs_ext_smo.cpp` & `src/exports.map`
- `build.sh`
- `tests/test_smo_unit.cpp`
- `bench/benchmark_smo.cpp`, `bench/run_smo_bench.py`, `bench/mtx_reader.hpp`

## Offline Integrity Check
```bash
sha256sum -c releases/v2.1/SHA256SUMS
```

## Git Log Snapshot
```text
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
