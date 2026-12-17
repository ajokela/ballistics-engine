#!/usr/bin/env bash
# Build and run the C integration test on Linux or macOS. Requires Cargo, jq and a C compiler.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

# Link the exact shared library Cargo just built, including with a custom target directory.
lib=$(cargo build --locked --lib --all-features --message-format=json-render-diagnostics |
  jq -er 'select(.reason == "compiler-artifact" and .target.name == "ballistics_engine")
          | .filenames[] | select(endswith(".so") or endswith(".dylib"))')

out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
"${CC:-cc}" -std=c11 tests/test_ffi.c "$lib" -Wl,-rpath,"${lib%/*}" -lm -o "$out/test_ffi"
"$out/test_ffi"
