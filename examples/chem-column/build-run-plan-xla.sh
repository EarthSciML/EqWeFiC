#!/bin/sh
# Build EarthSciIntegrator's `run_plan` with the `xla` feature, from the XLA pins (Makefile XLA_*_REV), so that
# `run_plan --compiler xla` builds every document of a plan with EarthSciAST's XLA compiler.
#   build-run-plan-xla.sh <build dir> <xla_extension dir>
# The binary goes to <build>/target-xla/release/examples/run_plan. The `xla` crate links the prebuilt
# xla_extension release (EarthSciAST's scripts/fetch-xla-extension.sh) and generates its bindings with
# libclang: LIBCLANG_PATH must name the directory of libclang.so when it is not on the default path.
set -eu
build=$1
export XLA_EXTENSION_DIR=$2
here=$(CDPATH= cd "$(dirname "$0")" && pwd)
src=$build/src/xla
export CARGO_TARGET_DIR="$build/target-xla"
ast=$src/EarthSciAST/pkg/earthsci-ast-rs
astdiff=$build/src/EarthSciASTDiff/pkg/earthsci-astdiff-rs
integrator=$src/EarthSciIntegrator/rust
# bindgen's clang does not find the compiler's own headers (stdbool.h) on some systems.
export BINDGEN_EXTRA_CLANG_ARGS="${BINDGEN_EXTRA_CLANG_ARGS:-} -I$(gcc -print-file-name=include)"

config=$build/cargo-config-run-plan-xla.toml
cat > "$config" <<CONFIG
[patch.crates-io]
earthsci-ast = { path = "$ast" }
earthsci-astdiff = { path = "$astdiff" }
CONFIG
# The same lock patch as the native run_plan's (build-cli.sh): the XLA pin's lock is the native pin's.
if ! git -C "$src/EarthSciIntegrator" apply --reverse --check "$here/run-plan-cargo-lock.patch" 2>/dev/null; then
    git -C "$src/EarthSciIntegrator" apply "$here/run-plan-cargo-lock.patch"
fi
printf '%s  %s\n' 37dfd5e31d13e32b2fd28fecea34ee56c784fc24a5351f5a43306d3830e1eff9 "$integrator/Cargo.lock" \
    | sha256sum --check
cargo +1.100.1 build --locked --release --manifest-path "$integrator/Cargo.toml" \
    --config "$config" -p earthsci-integrator --features xla --example run_plan
