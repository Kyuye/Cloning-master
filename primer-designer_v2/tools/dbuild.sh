#!/usr/bin/env bash
# Runs a cargo command inside the pinned build container.
#
# The container is the only place a Rust toolchain exists; the host stays clean.
# Files written to the bind mount are owned by the invoking user, not root.
#
#   tools/dbuild.sh test
#   tools/dbuild.sh build --target wasm32-unknown-unknown --release
#   tools/dbuild.sh clippy --all-targets -- -D warnings
set -euo pipefail

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
image="lab-primer-designer-build:1.90"

if ! docker image inspect "$image" >/dev/null 2>&1; then
  echo "building container image $image ..." >&2
  docker build -t "$image" "$repo"
fi

exec docker run --rm \
  --user "$(id -u):$(id -g)" \
  -v "$repo":/work \
  -w /work \
  -e HOME=/work/.cargo-home \
  -e CARGO_HOME=/work/.cargo-home \
  -e CARGO_TARGET_DIR=/work/target \
  `# Forwarded so tools/check_workbook.sh can ask a test for a sample file.` \
  -e DUMP_WORKBOOK="${DUMP_WORKBOOK:-}" \
  "$image" \
  cargo "$@"
