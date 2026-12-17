#!/usr/bin/env bash
# Cross-compiles the Windows exe from Linux with cargo-xwin; static C runtime, so nothing else
# needs installing on Windows.
# Usage: CARGO_TARGET_DIR=<dir> scripts/build_windows.sh [x64] [arm64]   (default x64)
# Writes dist/GeneCov_v<version>_windows_<arch>.exe and its .sha256; dist/ keeps only the
# current version of GeneCov.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
cd "${root}"
version=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
mkdir -p dist
[[ $# -gt 0 ]] || set -- x64
for tag in "$@"; do
  case ${tag} in
    x64) target=x86_64-pc-windows-msvc ;;
    arm64) target=aarch64-pc-windows-msvc ;;
    *) echo "Unknown architecture: ${tag} (use x64 or arm64)" >&2; exit 1 ;;
  esac
  RUSTFLAGS="-C target-feature=+crt-static --remap-path-prefix=${root}=/src --remap-path-prefix=${HOME}=/home" \
    cargo xwin build --release --target "${target}" -p genecov
  out="dist/GeneCov_v${version}_windows_${tag}.exe"
  cp "${CARGO_TARGET_DIR:-target}/${target}/release/GeneCov.exe" "${out}"
  (cd dist && sha256sum "$(basename "${out}")" > "$(basename "${out}").sha256")
  ls -la "${out}"
done
# Remove GeneCov builds of other versions.
for old in dist/GeneCov_v*_windows_*; do
  case ${old} in "dist/GeneCov_v${version}_windows_"*) ;; *) rm -f -- "${old}" ;; esac
done
