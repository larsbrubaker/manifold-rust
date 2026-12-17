#!/usr/bin/env bash
# Keep proof tooling out of the published library and its Cargo dependency graph.
# Upgrade the release, toolchain and official asset digests together.
set -euo pipefail
cd "$(dirname "$0")/.."
version=0.2026.12.13.c2ee748
rust=1.100.1
case "$(uname -sm)" in
    "Linux x86_64") platform=x86-linux; digest=89abcab3d7c28414c3f6b8a438e67a5d1f45d4432e67a6f565130be60d76e865 ;;
    "Linux aarch64") platform=arm64-linux; digest=5911851bd2a2083bf4072359f14d06c57f92c31ab17237f6e75506f3d4dfc5ac ;;
    "Darwin arm64") platform=arm64-macos; digest=cd4dadc450ecead8bc9b52a7e14f8da43d9d38d4fc57f157a23fc06a08afa6e3 ;;
    "Darwin x86_64") platform=x86-macos; digest=70042d176161d91590d1fc5ba785dcc510ae02ffeec040948108c99a96d2c4ef ;;
    *) echo "Use Linux or macOS for verification" >&2; exit 1 ;;
esac
if [[ "${1:-}" == "--install-toolchain" ]]; then
    rustup toolchain install "$rust" --profile minimal --no-self-update
fi
if ! rustup run "$rust" rustc --version; then
    echo "Install the proof toolchain with rustup toolchain install $rust --profile minimal" >&2
    exit 1
fi
asset="verus-$version-$platform.zip"
mkdir -p target/verus
work=$(mktemp -d target/verus/run.XXXXXXXX)
trap 'rm -rf "$work"' EXIT
archive="target/verus/$asset"
if [[ ! -f "$archive" ]]; then
    curl -fsSL --retry 3 "https://github.com/verus-lang/verus/releases/download/release/$version/$asset" -o "$work/download"
    echo "$digest  $work/download" | shasum -a 256 -c -
    mv "$work/download" "$archive"
fi
echo "$digest  $archive" | shasum -a 256 -c -
unzip -q "$archive" -d "$work"
"$work/verus-$platform/verus" --no-cheating --crate-type lib verification/verify.rs
