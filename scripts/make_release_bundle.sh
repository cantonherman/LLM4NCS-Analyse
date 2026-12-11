#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
VER="${1:-$(cat "${ROOT_DIR}/VERSION" | tr -d '[:space:]')}"
REL_DIR="${ROOT_DIR}/releases/${VER}"
mkdir -p "${REL_DIR}"

# 为核心交付头文件、适配层、构建与测试脚本生成 SHA256SUMS
(
    cd "${ROOT_DIR}"
    sha256sum \
        src/smo_types.hpp \
        src/smo_matching.hpp \
        src/smo_preprocess.hpp \
        src/smo_ordering.hpp \
        src/smo_driver.hpp \
        src/ncs_ext_smo.cpp \
        src/exports.map \
        build.sh \
        tests/test_smo_unit.cpp \
        bench/benchmark_smo.cpp \
        bench/run_smo_bench.py \
        bench/mtx_reader.hpp \
        bench/lists/default_opt_guard.txt \
        bench/lists/all69.txt \
        > "${REL_DIR}/SHA256SUMS"
)

COMMIT_SHA="$(git -C "${ROOT_DIR}" rev-parse --short HEAD 2>/dev/null || echo "N/A")"
COMMIT_FULL="$(git -C "${ROOT_DIR}" rev-parse HEAD 2>/dev/null || echo "N/A")"
cat << EOF > "${REL_DIR}/RELEASE_MANIFEST.md"
# 发布清单（Release Manifest）— NCSolver 外部 LDL^T SMO (${VER})

- **版本标签**：\`${VER}\`
- **Git 提交**：\`${COMMIT_FULL}\`（\`${COMMIT_SHA}\`）
- **生成时间**：$(date -u "+%Y-%m-%d %H:%M:%S UTC")
- **编译契约**：\`-std=c++17 -O2/-O3 -Wall -Wextra -Werror\`（零警告、零第三方依赖、零 \`std::memset\`、零 \`std::getenv\`）
- **ABI 与零拷贝契约**：核心入口 \`RunSmoCore(SmoInputView, SmoOptions, SmoCoreResult)\`（零拷贝 + 直接输出 \`invPerm\`）与 C ABI 打包 \`PackSmoResultToAbi\`（placement \`new\`）物理分离；\`NcsLdlSmoExport.h\` v1（\`NCS_LDL_SMO_MAGIC = 0x4E434C32\`），零 \`reserved[]\` 访问

## 宿主源码级零拷贝集成文件（核心头文件）
- \`src/smo_types.hpp\`（含 \`SmoInputView\`、\`SmoOptions\` 默认值、\`SmoCoreResult\`）
- \`src/smo_matching.hpp\`
- \`src/smo_preprocess.hpp\`
- \`src/smo_ordering.hpp\`
- \`src/smo_driver.hpp\`（\`RunSmoCore\` + \`PackSmoResultToAbi\` + \`RunExternalSmo\`）

## 外部旁路适配层、验证与基准工具
- \`src/ncs_ext_smo.cpp\` 与 \`src/exports.map\`（仅导出 \`ncs_ldl_external_smo\` 单符号）
- \`build.sh\`
- \`tests/test_smo_unit.cpp\`
- \`bench/benchmark_smo.cpp\`、\`bench/run_smo_bench.py\`、\`bench/mtx_reader.hpp\`
- \`bench/lists/default_opt_guard.txt\`（默认 52 矩阵精简优化集）与 \`bench/lists/all69.txt\`（69 矩阵全量归档集）

## 离线完整性校验命令
\`\`\`bash
sha256sum -c releases/${VER}/SHA256SUMS
\`\`\`

## Git 提交历史快照
\`\`\`text
$(git -C "${ROOT_DIR}" log -n 20 --stat --oneline 2>/dev/null || echo "无 Git 历史")
\`\`\`
EOF

git -C "${ROOT_DIR}" log --graph --decorate --oneline --all > "${ROOT_DIR}/releases/GIT_HISTORY.md" 2>/dev/null || true
echo "[OK] 已在 ${REL_DIR} 下生成中文发布清单与 SHA256SUMS"
