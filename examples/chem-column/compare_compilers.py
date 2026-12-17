#!/usr/bin/env python3
"""Compare the runs of one compiler with another's, step by step: XLA's against native's (make compare-xla).

  compare_compilers.py <runs dir A> <runs dir B>

For each run (free and reset, WRF-Chem rule and tolerance) present in both, and each step K both have written
(end_<K>.npz), reports whether the end states are bitwise identical and two differences over every value of every
field:
  relative  max |a - b| / max(|a|, |b|), over the values not below 1e-30 in both;
  scaled    max |a - b| / (1e-6 x the field's largest |b|), the difference in millionths of the field's scale,
            which ignores differences in values many orders of magnitude below it.
Prints the largest of each over the run and where it is, and the steps at a few times.
"""
import sys
from pathlib import Path

import numpy as np

RUNS = ["free-wrf-chem", "reset-wrf-chem", "free-tolerance", "reset-tolerance"]
SHOW = [1, 2, 3, 10, 30, 60, 120, 240, 430]


def step_diff(fa, fb):
    za, zb = np.load(fa), np.load(fb)
    bit = True
    worst = {"relative": (0.0, ""), "scaled": (0.0, "")}
    for f in za.files:
        x, y = za[f].astype(float), zb[f].astype(float)
        bit &= bool(np.array_equal(x, y))
        d = np.abs(x - y)
        mag = np.maximum(np.abs(x), np.abs(y))
        rel = np.where(mag > 1e-30, d / np.where(mag > 1e-30, mag, 1.0), 0.0)
        sc = d / (1e-6 * max(float(np.abs(y).max()), 1e-300))
        for name, e in (("relative", rel), ("scaled", sc)):
            i = int(np.argmax(e))
            if e.flat[i] > worst[name][0]:
                at = list(map(int, np.unravel_index(i, e.shape)))
                worst[name] = (float(e.flat[i]), f"{f}{at}: {x.flat[i]:.6e} against {y.flat[i]:.6e}")
    return bit, worst


def main():
    a, b = Path(sys.argv[1]), Path(sys.argv[2])
    print(f"# {b} against {a}")
    for run in RUNS:
        if not ((a / run).is_dir() and (b / run).is_dir()):
            continue
        ks = sorted(int(f.stem[4:]) for f in (b / run).glob("end_*.npz") if (a / run / f.name).exists())
        if not ks:
            continue
        nbit, top = 0, {"relative": (0.0, 0, ""), "scaled": (0.0, 0, "")}
        print(f"\n## {run}: {len(ks)} steps ({ks[0]}-{ks[-1]})")
        for k in ks:
            bit, w = step_diff(a / run / f"end_{k}.npz", b / run / f"end_{k}.npz")
            nbit += bit
            for name in top:
                if w[name][0] > top[name][0]:
                    top[name] = (w[name][0], k, w[name][1])
            if k in SHOW:
                print(f"  step {k:3d}: {'bitwise' if bit else 'differs'}, relative {w['relative'][0]:.1e}, "
                      f"scaled {w['scaled'][0]:.1e}")
        print(f"  {nbit} of {len(ks)} steps bitwise identical")
        for name, (v, k, where) in top.items():
            print(f"  largest {name} difference {v:.2e}, step {k}, {where}")


if __name__ == "__main__":
    main()
