#!/usr/bin/env python3
"""Compare the Julia runtime's runs with the Rust runtime's: the largest relative difference per species group.

  compare_runtimes.py <Julia runs dir> <Rust runs dir> [<output file>]

For each run directory present in both (free-wrf-chem, reset-wrf-chem, free-tolerance, reset-tolerance) and each step
whose end_<K>.npz both have, the relative difference of each element is |Julia - Rust| / max(|Rust|, f x the largest
|Rust| of that quantity at that step), so a value far below the quantity's largest one is compared on that scale:
f = 1e-3, as compare.py measures errors against WRF-Chem, and f = 1e-9, which also compares values a million times
smaller. Reports, per run, the largest over all steps and elements for the gases, each aerosol component (by section
and level), aerosol number, aerosol water and hysteresis water, with the step and quantity where it occurs, and the
gases with the largest differences.
"""
import sys
from pathlib import Path

import numpy as np

COMPS = ["SO4", "NO3", "Cl", "CO3", "NH4", "Na", "Ca", "OIN", "OC", "BC"]
RUNS = ["free-wrf-chem", "reset-wrf-chem", "free-tolerance", "reset-tolerance"]
FLOORS = (1e-3, 1e-9)


def quantities(f):
    d = np.load(f)
    out = {}
    for k in d.files:
        x = np.asarray(d[k], float)
        if k == "r":
            for c, n in enumerate(COMPS):
                out[f"aerosol {n}"] = x[:, :, c]
        else:
            out[k] = x
    return out


def group(name):
    if name.startswith("gas_"):
        return "gases"
    return {"n": "aerosol number", "water": "aerosol water", "hysw": "hysteresis water"}.get(name, name)


def compare(a, b, floor):
    worst, gases, steps = {}, {}, []
    for fa in sorted(a.glob("end_*.npz"), key=lambda p: int(p.stem[4:])):
        k = int(fa.stem[4:])
        fb = b / fa.name
        if not fb.exists():
            continue
        steps.append(k)
        A, B = quantities(fa), quantities(fb)
        for n in sorted(set(A) & set(B)):
            x, y = A[n], B[n]
            if x.shape != y.shape:
                raise SystemExit(f"{fa}: {n} has shape {x.shape}, the Rust run's {y.shape}")
            scale = floor * np.max(np.abs(y)) if y.size and np.any(y) else np.finfo(float).tiny
            with np.errstate(invalid="ignore"):
                r = np.abs(x - y) / np.maximum(np.abs(y), scale)
            r[np.isnan(x) & np.isnan(y)] = 0.0
            r[np.isnan(r)] = np.inf
            v = float(np.max(r)) if r.size else 0.0
            g = group(n)
            if v > worst.get(g, (-1.0,))[0]:
                worst[g] = (v, k, n)
            if n.startswith("gas_") and v > gases.get(n, (-1.0,))[0]:
                gases[n] = (v, k)
    return steps, worst, gases


def main():
    jl, rs = Path(sys.argv[1]), Path(sys.argv[2])
    lines = ["# Julia runtime against Rust runtime: largest relative difference per species group",
             "# |Julia - Rust| / max(|Rust|, f x the largest |Rust| of the quantity at that step)"]
    for run in RUNS:
        if not ((jl / run).is_dir() and (rs / run).is_dir()):
            continue
        for floor in FLOORS:
            steps, worst, gases = compare(jl / run, rs / run, floor)
            if not steps:
                break
            lines += ["", f"## {run}: {len(steps)} steps ({steps[0]}-{steps[-1]}), f = {floor:g}"]
            for g in sorted(worst):
                v, k, n = worst[g]
                lines.append(f"  {g:24s} {v:9.2e}  (step {k}, {n})")
            top = sorted(gases.items(), key=lambda kv: -kv[1][0])[:6]
            lines.append("  largest gases: " + ", ".join(f"{n[4:]} {v:.1e} (step {k})" for n, (v, k) in top))
    text = "\n".join(lines) + "\n"
    if len(sys.argv) > 3:
        Path(sys.argv[3]).parent.mkdir(parents=True, exist_ok=True)
        Path(sys.argv[3]).write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
