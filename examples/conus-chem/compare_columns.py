"""Compare the end states of a sample's columns (run_sample.py) with WRF-Chem's, step by step the same start and forcing.

  compare_columns.py <requests.jsonl> <run_sample.py's out dir>

Per species group the root-mean-square difference over a column's levels, divided by the root mean square of
WRF-Chem's own change over the step (process) and of its end value (state). Gases in ppmv, aerosol per section.
"""
import json
from pathlib import Path
import sys

import numpy as np

GASES = ("O3", "NO", "NO2", "HNO3", "NH3", "SO2", "H2SO4", "HCl", "HCHO", "PAN", "OH", "HO2", "H2O2", "CO")
COMPONENTS = ("SO4", "NO3", "Cl", "CO3", "NH4", "Na", "Ca", "OIN", "OC", "BC")


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def column(states, end, name):
    """{quantity: (difference/change, difference/value)} of one column."""
    conv = end[f"{name}|conv"]
    nl = conv.size
    out = {}

    def add(key, start, ours, theirs):
        out[key] = (rms(ours - theirs) / max(rms(theirs - start), 1e-300), rms(ours - theirs) / max(rms(theirs), 1e-300))
    for g in GASES:
        key = f"CBMZColumn.{g}"
        if key in states and f"{name}|gas_{g}" in end:
            s = np.asarray(states[key], float) / conv
            add(g, s[0], s[-1], end[f"{name}|gas_{g}"])
    r = np.asarray(states["Aerosol.r"], float)
    r = [r[k].reshape((nl, 8, 10), order="F") for k in (0, -1)]
    for c, cn in enumerate(COMPONENTS):
        add(cn, r[0][..., c], r[1][..., c], end[f"{name}|r"][..., c])
        add(cn + " total", r[0][..., c].sum(1), r[1][..., c].sum(1), end[f"{name}|r"][..., c].sum(1))
    n = np.asarray(states["Aerosol.n"], float)
    n = [n[k].reshape((nl, 8), order="F") for k in (0, -1)]
    add("number", n[0], n[1], end[f"{name}|n"])
    return out


def main():
    requests, out = Path(sys.argv[1]), Path(sys.argv[2])
    end = np.load(f"{requests}.npz")
    names = [json.loads(line)["json"][4:-5] for line in requests.open()]
    table = {n: column(json.loads((out / f"out_{n}.json").read_text())["states"], end, n) for n in names
             if (out / f"out_{n}.json").exists()}
    (out / "differences.json").write_text(json.dumps(table, indent=1) + "\n")
    print(f"{len(table)} columns\n\n| Quantity | median, of the change | largest, of the change | median, of the value | largest, of the value | worst column |")
    print("| --- | ---: | ---: | ---: | ---: | --- |")
    for q in next(iter(table.values())):
        a = np.array([[t[q][0], t[q][1]] for t in table.values()])
        print(f"| {q} | {np.median(a[:, 0]):.1e} | {a[:, 0].max():.1e} | {np.median(a[:, 1]):.1e} | {a[:, 1].max():.1e} | "
              f"{list(table)[int(a[:, 1].argmax())]} |")


if __name__ == "__main__":
    main()
