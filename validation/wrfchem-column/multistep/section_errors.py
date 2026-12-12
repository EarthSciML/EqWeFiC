#!/usr/bin/env python3
"""Section-resolved errors (what section moving changes; summed-over-section totals cannot see it).

  section_errors.py <case> <outdir> [<outdir> ...] [--levs 8-17]

Per section: the relative error of the section's main-ion amount (sulfate + nitrate + chloride + ammonium, mol/mol)
against WRF-Chem's end of step, (ours - WRF)/WRF, at the levels --levs; reported as the mean over steps and levels
of the signed error, the mean of |error|, and the 95% moving-block bootstrap interval of the step-mean signed error.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare as cp  # noqa: E402
import metrics as mt  # noqa: E402
import stepdata as sd  # noqa: E402
from msrun import case_mw  # noqa: E402

ION = [0, 1, 2, 4]


def main():
    a = sys.argv[1:]
    lo, hi = 8, 17
    if "--levs" in a:
        i = a.index("--levs"); lo, hi = map(int, a[i + 1].split("-")); del a[i:i + 2]
    case, outs = a[0], a[1:]
    mw = case_mw(case)
    L = slice(lo - 1, hi)
    for od in outs:
        E = []
        for K in cp.steps_of(od):
            o = np.load(Path(od) / f"end_{K}.npz")["r"][:, :, ION].sum(2)
            w = sd.wrf_state(K, "end", mw)["r"][:, :, ION].sum(2)
            E.append(((o - w) / w)[L])
        E = np.array(E)                       # step, lev, sec
        print(f"== {od} ({len(E)} steps, levels {lo}-{hi})")
        print("section | mean signed rel err [95% interval of the step means] | mean |rel err| | max |rel err|")
        for s in range(E.shape[2]):
            x = E[:, :, s].mean(1)
            print(f"  {s + 1} | {mt.fmt_ci(x, mt.BLOCK)} | {np.abs(E[:, :, s]).mean():.2e} | {np.abs(E[:, :, s]).max():.2e}")


if __name__ == "__main__":
    main()
