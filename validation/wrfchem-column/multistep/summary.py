#!/usr/bin/env python3
"""Summary tables for the multi-step runs (metrics.py explains every quantity and metric).

  summary.py <case> <free outdir> <reset outdir> [--ref wrf|<outdir>] [--steps 364,365,...] [--levs 1,10,...]
             [--windows 5,10] [--vars NH3,NO3,...]

For each quantity (gases, particles summed over the sections, gas-plus-particle totals TNO3/TNH/TCl, and particles
without the oscillating small sections at mid levels, SO4x/NO3x/NH4x/Clx/H2O_aerx):
  1. per step (at --steps): column totals of the reference, and the column error of the free and the reset run in
     units of the reference's own change over the step G: signed and summed absolute per-level, with the column
     relative error; the relative error at a few levels (--levs)
  2. W-step means (--windows): the errors of W-step averages, per window, free and reset
  3. per level: the time mean over all steps of the relative error at --levs, with 95% moving-block bootstrap
     intervals, free and reset
Use "-" for a run that is not there.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import metrics as mt  # noqa: E402
from msrun import case_mw  # noqa: E402


def arg(a, name, default, conv):
    if name in a:
        i = a.index(name); v = conv(a[i + 1]); del a[i:i + 2]; return v
    return default


def main():
    a = sys.argv[1:]
    ref = arg(a, "--ref", "wrf", str)
    steps = arg(a, "--steps", None, lambda s: [int(x) for x in s.split(",")])
    levs = arg(a, "--levs", [1, 5, 10, 15, 20], lambda s: [int(x) for x in s.split(",")])
    wins = arg(a, "--windows", [5, 10], lambda s: [int(x) for x in s.split(",")])
    vars_ = arg(a, "--vars", mt.VARS, lambda s: s.split(","))
    case, free, reset = a[0], a[1], a[2]
    mw = case_mw(case)
    runs = {"free": mt.series(free, mw, ref) if free != "-" else {},
            "reset": mt.series(reset, mw, ref) if reset != "-" else {}}
    ks = sorted(set(runs["free"]) | set(runs["reset"]))
    shown = [k for k in ks if k in steps] if steps else ks
    for v in vars_:
        print(f"\n### {v}")
        print("step | col ref | free: col err / ref step change | reset: col err / ref step change | free rel err at levels "
              + ",".join(map(str, levs)) + " | reset rel err at levels")
        for K in shown:
            row, per = None, []
            out = []
            for name in ("free", "reset"):
                S = runs[name]
                if K not in S or v not in S[K][0]:
                    out.append("-"); per.append("-"); continue
                o, r, s, m = S[K]
                if row is None:
                    row = [f"{K}", f"{np.sum(r[v] * m):.4e}"]
                R = np.sum(r[v] * m)
                G = np.sum(np.abs(r[v] - s[v]) * m)
                F = np.sum(o[v] * m)
                A = np.sum(np.abs(o[v] - r[v]) * m)
                out.append(f"{mt.f3((F - R) / G)} abs {mt.f3(A / G, False)} (rel {(F - R) / abs(R):+.2e})")
                fl = 1e-3 * np.max(np.abs(r[v]))
                e = (o[v] - r[v]) / np.maximum(np.abs(r[v]), fl)
                per.append(" ".join(f"{e[L - 1]:+.1e}" for L in levs))
            if row is not None:
                print(" | ".join(row + out + per))
        for W in wins:
            ew = {n: mt.window_errors(runs[n], v, W) for n in runs}
            starts = sorted(set().union(*[set(x[:, 0].astype(int)) if len(x) else set() for x in ew.values()]))
            if not starts:
                continue
            print(f"{W}-step means: first step | free: signed, abs (/ mean G) | reset: signed, abs")
            for k0 in starts:
                cells = []
                for n in ("free", "reset"):
                    x = ew[n]
                    row = x[x[:, 0] == k0] if len(x) else []
                    cells.append(f"{mt.f3(row[0][1])}, {mt.f3(row[0][2], False)}" if len(row) else "-")
                print(f"  {k0}-{k0 + W - 1} | {cells[0]} | {cells[1]}")
            cells = []
            for n in ("free", "reset"):
                x = ew[n]
                cells.append(f"signed {mt.fmt_ci(x[:, 1], 1)}, abs {mt.fmt_ci(x[:, 2], 1)}" if len(x) else "-")
            print(f"  mean [95% interval] | {cells[0]} | {cells[1]}")
        cells = []
        for n in ("free", "reset"):
            S = runs[n]
            if not S or not any(v in x[0] for x in S.values()):
                cells.append("-"); continue
            le = mt.level_errors(S, v, levs)
            cells.append("  ".join(f"L{L} {mt.f3(m_)} [{mt.f3(lo)}, {mt.f3(hi)}]" for L, (m_, lo, hi) in le.items()))
        print(f"time-mean rel err per level [95% interval]: free {cells[0]} | reset {cells[1]}")


if __name__ == "__main__":
    main()
