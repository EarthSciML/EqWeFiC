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
# Resolve the four local packages against the upstream lock, then check the whole
# resolved lockfile before compiling. All other dependencies keep their locked versions.
cargo +1.100.1 metadata --manifest-path "$ast/Cargo.toml" --config "$build/cargo-config.toml" --format-version 1 >/dev/null
printf '%s  %s\n' '148b28afcba822ff99fa03270bd8632a772079746a49c4fad10d48d4eb249d88' "$ast/Cargo.lock" | sha256sum --check
cargo +1.100.1 build --locked --release --manifest-path "$ast/Cargo.toml" \
    --config "$build/cargo-config.toml" -p earthsci-ast-cli --features integrator,earthsci-integrator/zarr-output
