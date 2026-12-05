#!/bin/sh
# Build the upstream CLI with all three EarthSciML crates from pinned main commits.
set -eu
build=$1
ast=$build/src/EarthSciAST/pkg/earthsci-ast-rs
integrator=$build/src/EarthSciIntegrator/rust
cat > "$build/cargo-config.toml" <<CONFIG
[patch.crates-io]
earthsci-astdiff = { path = "$build/src/EarthSciASTDiff/pkg/earthsci-astdiff-rs" }
earthsci-integrator = { path = "$integrator/earthsci-integrator" }
earthsci-integrator-planner = { path = "$integrator/earthsci-integrator-planner" }
earthsci-integrator-solvers = { path = "$integrator/earthsci-integrator-solvers" }
CONFIG
export CARGO_TARGET_DIR="$build/target"
# The pinned integrator adds rmp and rmp-serde to the CLI's dependency graph.
# Apply the exact local-package lock once, including the two registry checksums.
lock_patch=$(CDPATH= cd "$(dirname "$0")" && pwd)/cli-cargo-lock.patch
if ! git -C "$build/src/EarthSciAST" apply --reverse --check "$lock_patch" 2>/dev/null; then
    git -C "$build/src/EarthSciAST" apply "$lock_patch"
fi
printf '%s  %s\n' 'cc4598cd2b360f0c3eb6b8ffac3600f0114642b173d9c79820b27ff2ab0a3676' "$ast/Cargo.lock" | sha256sum --check
cargo +1.100.1 metadata --locked --manifest-path "$ast/Cargo.toml" --config "$build/cargo-config.toml" --format-version 1 >/dev/null
cargo +1.100.1 build --locked --release --manifest-path "$ast/Cargo.toml" \
    --config "$build/cargo-config.toml" -p earthsci-ast-cli --features integrator,earthsci-integrator/zarr-output
