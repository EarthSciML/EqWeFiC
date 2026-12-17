#!/bin/sh
# Build the release `esm` CLI with all three EarthSciML crates from the pinned main commits.
#   build-cli.sh <build dir>        the native build, in <build>/target
# EarthSciASTDiff and EarthSciIntegrator come in as path patches of EarthSciAST's workspace; the lock patch records
# the exact local-package lock (the patched packages lose their registry sources).
set -eu
build=$1
here=$(CDPATH= cd "$(dirname "$0")" && pwd)
src=$build/src
export CARGO_TARGET_DIR="$build/target"
ast=$src/EarthSciAST/pkg/earthsci-ast-rs
integrator=$src/EarthSciIntegrator/rust
config=$build/cargo-config-cli.toml
cat > "$config" <<CONFIG
[patch.crates-io]
earthsci-astdiff = { path = "$src/EarthSciASTDiff/pkg/earthsci-astdiff-rs" }
earthsci-integrator = { path = "$integrator/earthsci-integrator" }
earthsci-integrator-planner = { path = "$integrator/earthsci-integrator-planner" }
earthsci-integrator-solvers = { path = "$integrator/earthsci-integrator-solvers" }
CONFIG
if ! git -C "$src/EarthSciAST" apply --reverse --check "$here/cli-cargo-lock.patch" 2>/dev/null; then
    git -C "$src/EarthSciAST" apply "$here/cli-cargo-lock.patch"
fi
printf '%s  %s\n' 2a39cb9e126247e104b73b68b5eb2ee6826ff29978d5301645430a5d27669f05 "$ast/Cargo.lock" | sha256sum --check
cargo +1.100.1 metadata --locked --manifest-path "$ast/Cargo.toml" --config "$config" --format-version 1 >/dev/null
cargo +1.100.1 build --locked --release --manifest-path "$ast/Cargo.toml" \
    --config "$config" -p earthsci-ast-cli --features integrator,earthsci-integrator/zarr-output
