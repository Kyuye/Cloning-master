#!/usr/bin/env bash
# Builds the shippable offline bundle: dist/index.html, one self-contained file.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo"

echo "== tests =="
tools/dbuild.sh test --workspace

echo "== wasm (release, offline) =="
tools/dbuild.sh build -p wasm-api --target wasm32-unknown-unknown --release --offline

echo "== wasm module inspection =="
python3 -I tools/wasm_inspect.py target/wasm32-unknown-unknown/release/wasm_api.wasm

echo "== bundle =="
python3 -I tools/bundle.py

echo
echo "Done. Open dist/index.html in a browser, or serve it from 127.0.0.1."
