#!/usr/bin/env python3
"""Run statistics over all steps of one multi-step output directory (metrics.py explains every metric).

  stats.py <case> <outdir> [ref: wrf | <outdir>] [--windows 5,10]

Per quantity:
  step    per-step column error / step change G: signed (median, mean, max|.|), abs (median, max), column relative
          error (median, max|.|) -- the original metric -- and the means of signed and abs with 95% moving-block
          bootstrap intervals
  W-step  errors of W-step averages / mean G: mean over windows [95% bootstrap interval] and max, signed and abs
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import metrics as mt  # noqa: E402
import msrun  # noqa: E402


def main():
    a = sys.argv[1:]
    wins = [5, 10]
    if "--windows" in a:
        i = a.index("--windows"); wins = [int(x) for x in a[i + 1].split(",")]; del a[i:i + 2]
    case, od = a[0], a[1]
    ref = a[2] if len(a) > 2 else "wrf"
    mw = msrun.case_mw(case)
    S = mt.series(od, mw, ref)
    for v in mt.VARS:
        e = mt.step_errors(S, v)
        if not len(e):
            continue
        rel = []
        for K, (o, r, s, m) in sorted(S.items()):
            if v in o and v in r:
                rel.append((np.sum(o[v] * m) - np.sum(r[v] * m)) / np.sum(r[v] * m))
        rel = np.array(rel)
        print(f"{v:9s} n={len(e)} step: signed median {mt.f3(np.median(e[:,1]))} mean {mt.fmt_ci(e[:,1], mt.BLOCK)} "
              f"max|.| {mt.f3(np.abs(e[:,1]).max(), False)} (step {int(e[np.argmax(np.abs(e[:,1])),0])}) | abs median "
              f"{mt.f3(np.median(e[:,2]), False)} mean {mt.fmt_ci(e[:,2], mt.BLOCK)} max {mt.f3(e[:,2].max(), False)} | col rel err median "
              f"{np.median(rel):+.2e} max|.| {np.abs(rel).max():.2e}")
        for W in wins:
            w = mt.window_errors(S, v, W)
            if len(w) < 1:
                continue
            print(f"{'':9s} {W:2d}-step means (n={len(w)}): signed mean {mt.fmt_ci(w[:,1], 1)} max|.| "
                  f"{mt.f3(np.abs(w[:,1]).max(), False)} | abs mean {mt.fmt_ci(w[:,2], 1)} max {mt.f3(w[:,2].max(), False)}")


if __name__ == "__main__":
    main()
