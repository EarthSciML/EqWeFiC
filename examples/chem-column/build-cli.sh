#!/bin/sh
# Build the release `esm` CLI and EarthSciIntegrator's `run_plan` from the pinned commits.
#   build-cli.sh <build dir>
# Both go to <build>/target: <build>/target/release/esm and <build>/target/release/examples/run_plan.
# Each workspace gets the other pinned crates as path patches; the lock patches below record the
# exact local-package locks (the patched packages lose their registry sources).
set -eu
build=$1
here=$(CDPATH= cd "$(dirname "$0")" && pwd)
src=$build/src
export CARGO_TARGET_DIR="$build/target"
ast=$src/EarthSciAST/pkg/earthsci-ast-rs
astdiff=$src/EarthSciASTDiff/pkg/earthsci-astdiff-rs
integrator=$src/EarthSciIntegrator/rust

apply_lock() {  # <repo> <patch> <lock file> <sha256>
    if ! git -C "$1" apply --reverse --check "$2" 2>/dev/null; then
        git -C "$1" apply "$2"
    fi
    printf '%s  %s\n' "$4" "$3" | sha256sum --check
}

# The esm CLI: EarthSciAST's workspace, with EarthSciASTDiff and EarthSciIntegrator from the pins.
config=$build/cargo-config-cli.toml
cat > "$config" <<CONFIG
[patch.crates-io]
earthsci-astdiff = { path = "$astdiff" }
earthsci-integrator = { path = "$integrator/earthsci-integrator" }
earthsci-integrator-planner = { path = "$integrator/earthsci-integrator-planner" }
earthsci-integrator-solvers = { path = "$integrator/earthsci-integrator-solvers" }
CONFIG
apply_lock "$src/EarthSciAST" "$here/cli-cargo-lock.patch" "$ast/Cargo.lock" \
    b1369c2fdb9b93718ced2e11582d4caf28fbbcfa6c611b405dd6634b357b64bc
cargo +1.100.1 build --locked --release --manifest-path "$ast/Cargo.toml" \
    --config "$config" -p earthsci-ast-cli --features integrator,earthsci-integrator/zarr-output

# run_plan: EarthSciIntegrator's workspace, with EarthSciAST and EarthSciASTDiff from the pins.
config=$build/cargo-config-run-plan.toml
cat > "$config" <<CONFIG
[patch.crates-io]
earthsci-ast = { path = "$ast" }
earthsci-astdiff = { path = "$astdiff" }
CONFIG
apply_lock "$src/EarthSciIntegrator" "$here/run-plan-cargo-lock.patch" "$integrator/Cargo.lock" \
    37dfd5e31d13e32b2fd28fecea34ee56c784fc24a5351f5a43306d3830e1eff9
cargo +1.100.1 build --locked --release --manifest-path "$integrator/Cargo.toml" \
    --config "$config" -p earthsci-integrator --example run_plan
