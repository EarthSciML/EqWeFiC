#!/bin/sh
# Build EarthSciIntegrator's run_plan for the benchmark from three checkouts, writing into none of them.
#   bench-build-run-plan.sh <out dir> <EarthSciIntegrator> <EarthSciAST> <EarthSciASTDiff>
# The run_plan is <out dir>/target/release/examples/run_plan. EarthSciIntegrator's Rust workspace is copied, with
# its file times, to <out dir>/integrator-rust, so that the path patches of EarthSciAST and EarthSciASTDiff
# rewrite the copy's lock file and cargo rebuilds only what changed since the last build.
set -eu
out=$1
integrator=$(CDPATH= cd "$2" && pwd)
ast=$(CDPATH= cd "$3" && pwd)
astdiff=$(CDPATH= cd "$4" && pwd)
mkdir -p "$out"
copy=$out/integrator-rust
rm -rf "$copy.new"
mkdir -p "$copy.new"
(cd "$integrator/rust" && tar --exclude=./target -cf - .) | (cd "$copy.new" && tar -xf -)
# The lock file cargo resolved last time, while the checkout's lock file is the same: keep it and its time.
if [ -f "$out/Cargo.lock.source" ] && cmp -s "$integrator/rust/Cargo.lock" "$out/Cargo.lock.source"; then
    cp -p "$out/Cargo.lock.resolved" "$copy.new/Cargo.lock"
fi
rm -rf "$copy"
mv "$copy.new" "$copy"
config=$out/cargo-config.toml
cat > "$config" <<CONFIG
[patch.crates-io]
earthsci-ast = { path = "$ast/pkg/earthsci-ast-rs" }
earthsci-astdiff = { path = "$astdiff/pkg/earthsci-astdiff-rs" }
CONFIG
CARGO_TARGET_DIR=$out/target cargo +1.100.1 build --release --manifest-path "$copy/Cargo.toml" \
    --config "$config" -p earthsci-integrator --example run_plan
cp -p "$integrator/rust/Cargo.lock" "$out/Cargo.lock.source"
cp -p "$copy/Cargo.lock" "$out/Cargo.lock.resolved"
