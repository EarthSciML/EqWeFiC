#!/bin/sh
# Build the upstream CLI with all three EarthSciML crates from pinned commits.
#   build-cli.sh <build dir>        the native build, from main commits, in <build>/target
#   build-cli.sh <build dir> xla    the XLA build, from the XLA branches, in <build>/target-xla;
#                                   XLA_EXTENSION_DIR must name the unpacked xla_extension
set -eu
build=$1
variant=${2:-native}
here=$(CDPATH= cd "$(dirname "$0")" && pwd)
if [ "$variant" = xla ]; then
    src=$build/src-xla
    export CARGO_TARGET_DIR="$build/target-xla"
    lock_patch=$here/cli-xla-cargo-lock.patch
    lock_sum=1cdb567bff6169fa9520b242c439c2ddd8cfbc1885df40bd183bf8bc18dbed2a
    features=integrator,earthsci-integrator/zarr-output,xla
    # The xla crate links the prebuilt extension; give the CLI binary its run path.
    export RUSTFLAGS="-C link-arg=-Wl,-rpath,$XLA_EXTENSION_DIR/lib"
else
    src=$build/src
    export CARGO_TARGET_DIR="$build/target"
    lock_patch=$here/cli-cargo-lock.patch
    lock_sum=cc4598cd2b360f0c3eb6b8ffac3600f0114642b173d9c79820b27ff2ab0a3676
    features=integrator,earthsci-integrator/zarr-output
fi
ast=$src/EarthSciAST/pkg/earthsci-ast-rs
integrator=$src/EarthSciIntegrator/rust
config=$build/cargo-config-$variant.toml
cat > "$config" <<CONFIG
[patch.crates-io]
earthsci-astdiff = { path = "$src/EarthSciASTDiff/pkg/earthsci-astdiff-rs" }
earthsci-integrator = { path = "$integrator/earthsci-integrator" }
earthsci-integrator-planner = { path = "$integrator/earthsci-integrator-planner" }
earthsci-integrator-solvers = { path = "$integrator/earthsci-integrator-solvers" }
CONFIG
# The patched packages lose their registry sources in the lock (and the native
# pins add rmp and rmp-serde). Apply the exact local-package lock once.
if ! git -C "$src/EarthSciAST" apply --reverse --check "$lock_patch" 2>/dev/null; then
    git -C "$src/EarthSciAST" apply "$lock_patch"
fi
printf '%s  %s\n' "$lock_sum" "$ast/Cargo.lock" | sha256sum --check
cargo +1.100.1 metadata --locked --manifest-path "$ast/Cargo.toml" --config "$config" --format-version 1 >/dev/null
cargo +1.100.1 build --locked --release --manifest-path "$ast/Cargo.toml" \
    --config "$config" -p earthsci-ast-cli --features "$features"
