#!/usr/bin/env python3
"""Side-by-side table of run metrics (metrics.py): per quantity and run, the mean over steps of the summed |per-level
error| / G (abs) and of the signed column error / G, per step and for 5- and 10-step means, with 95% intervals.

  compare_runs.py <case> name=<outdir> [name=<outdir> ...] [--vars NO3,NH4,...]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import metrics as mt  # noqa: E402
from msrun import case_mw  # noqa: E402


def main():
    a = sys.argv[1:]
    vars_ = mt.VARS
    if "--vars" in a:
        i = a.index("--vars"); vars_ = a[i + 1].split(","); del a[i:i + 2]
    mw = case_mw(a[0])
    runs = [(x.split("=", 1)[0], mt.series(x.split("=", 1)[1], mw)) for x in a[1:]]
    print("quantity | run | per step: abs [95%], signed [95%] | 5-step means: abs, signed | 10-step means: abs, signed")
    for v in vars_:
        for name, S in runs:
            e = mt.step_errors(S, v)
            if not len(e):
                continue
            cells = [f"{mt.fmt_ci(e[:, 2], mt.BLOCK)}, {mt.fmt_ci(e[:, 1], mt.BLOCK)}"]
            for W in (5, 10):
                w = mt.window_errors(S, v, W)
                cells.append(f"{mt.fmt_ci(w[:, 2], 1)}, {mt.fmt_ci(w[:, 1], 1)}" if len(w) else "-")
            print(f"{v} | {name} (n={len(e)}) | " + " | ".join(cells))


if __name__ == "__main__":
    main()
