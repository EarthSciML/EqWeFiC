#!/bin/sh
# Build the release `esm` CLI with the XLA compiler (`esm run --compiler xla`), in <build>/target-xla.
#   build-cli-xla.sh <build dir>
# XLA_EXTENSION_DIR must name the unpacked xla_extension. EarthSciAST comes from <build>/src-xla (the native pin plus
# the XLA lowering of recurrence sweeps); EarthSciASTDiff and EarthSciIntegrator are the native build's checkouts in
# <build>/src, patched in as for the native build (build-cli.sh). The XLA branch leaves EarthSciAST's Cargo.lock as it
# is on the native pin, so the same lock patch and checksum apply.
set -eu
build=$1
here=$(CDPATH= cd "$(dirname "$0")" && pwd)
src=$build/src
ast_src=$build/src-xla/EarthSciAST
export CARGO_TARGET_DIR="$build/target-xla"
# The xla crate links the prebuilt extension (the CLI binary gets its run path) and generates its bindings with
# bindgen, which may not find the compiler's own headers by itself.
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$XLA_EXTENSION_DIR/lib"
export BINDGEN_EXTRA_CLANG_ARGS="${BINDGEN_EXTRA_CLANG_ARGS:--I$(gcc -print-file-name=include)}"
ast=$ast_src/pkg/earthsci-ast-rs
integrator=$src/EarthSciIntegrator/rust
config=$build/cargo-config-xla.toml
cat > "$config" <<CONFIG
[patch.crates-io]
earthsci-astdiff = { path = "$src/EarthSciASTDiff/pkg/earthsci-astdiff-rs" }
earthsci-integrator = { path = "$integrator/earthsci-integrator" }
earthsci-integrator-planner = { path = "$integrator/earthsci-integrator-planner" }
earthsci-integrator-solvers = { path = "$integrator/earthsci-integrator-solvers" }
CONFIG
if ! git -C "$ast_src" apply --reverse --check "$here/cli-cargo-lock.patch" 2>/dev/null; then
    git -C "$ast_src" apply "$here/cli-cargo-lock.patch"
fi
printf '%s  %s\n' 2a39cb9e126247e104b73b68b5eb2ee6826ff29978d5301645430a5d27669f05 "$ast/Cargo.lock" | sha256sum --check
cargo +1.100.1 metadata --locked --manifest-path "$ast/Cargo.toml" --config "$config" --format-version 1 >/dev/null
cargo +1.100.1 build --locked --release --manifest-path "$ast/Cargo.toml" \
    --config "$config" -p earthsci-ast-cli --features integrator,earthsci-integrator/zarr-output,xla
