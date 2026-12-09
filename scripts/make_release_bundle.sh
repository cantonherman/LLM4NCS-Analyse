#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
VER="${1:-$(cat "${ROOT_DIR}/VERSION" | tr -d '[:space:]')}"
REL_DIR="${ROOT_DIR}/releases/${VER}"
mkdir -p "${REL_DIR}"

# Generate SHA256SUMS for core delivery headers, adapter, build & test scripts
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
        > "${REL_DIR}/SHA256SUMS"
)

# Generate RELEASE_MANIFEST.md
COMMIT_SHA="$(git -C "${ROOT_DIR}" rev-parse --short HEAD 2>/dev/null || echo "N/A")"
COMMIT_FULL="$(git -C "${ROOT_DIR}" rev-parse HEAD 2>/dev/null || echo "N/A")"
cat << EOF > "${REL_DIR}/RELEASE_MANIFEST.md"
# Release Manifest — NCSolver External LDL^T SMO (${VER})

- **Version Tag**: \`${VER}\`
- **Git Commit**: \`${COMMIT_FULL}\` (\`${COMMIT_SHA}\`)
- **Generated At**: $(date -u "+%Y-%m-%d %H:%M:%S UTC")
- **Build Contract**: \`-std=c++17 -O2/-O3 -Wall -Wextra -Werror\` (zero warnings, zero external dependencies)
- **ABI Contract**: \`NcsLdlSmoExport.h\` v1 (\`NCS_LDL_SMO_MAGIC = 0x4E434C32\`), zero \`reserved[]\` access

## Core Source-Integration Files (Zero-Copy Internal Drop-in)
- \`src/smo_types.hpp\`
- \`src/smo_matching.hpp\`
- \`src/smo_preprocess.hpp\`
- \`src/smo_ordering.hpp\`
- \`src/smo_driver.hpp\`

## External Bypass Adapter & Verification Files
- \`src/ncs_ext_smo.cpp\` & \`src/exports.map\`
- \`build.sh\`
- \`tests/test_smo_unit.cpp\`
- \`bench/benchmark_smo.cpp\`, \`bench/run_smo_bench.py\`, \`bench/mtx_reader.hpp\`

## Offline Integrity Check
\`\`\`bash
sha256sum -c releases/${VER}/SHA256SUMS
\`\`\`

## Git Log Snapshot
\`\`\`text
$(git -C "${ROOT_DIR}" log -n 20 --stat --oneline 2>/dev/null || echo "No git history")
\`\`\`
EOF

git -C "${ROOT_DIR}" log --graph --decorate --oneline --all > "${ROOT_DIR}/releases/GIT_HISTORY.md" 2>/dev/null || true
echo "[OK] Generated release bundle metadata under ${REL_DIR}"
