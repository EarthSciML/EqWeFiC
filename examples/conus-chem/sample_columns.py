"""Choose a sample of columns and steps of the reference run that spans what makes columns differ.

  sample_columns.py <run directory> <tiled run's log> <sample.json> [--steps 6,33,...] [--per-class N]

The dump hooks of the instrumented WRF-Chem write the first column of a tile, so the columns to choose from are the
first ones of the tiles that the log lists. Each of them in the interior of the grid, at each of the steps, is put in a class: land or sea, sun up or down, cloud or none, and clean or
polluted (NOx of the lowest layer below or above the median of its surface kind at that step). From every class
that occurs the script takes N at random (a fixed seed), so rare classes are as well represented as common ones. The
sample file gives each column's class and what WRF-Chem's history says of it. It also gives the share of
those columns its class has, so that a mean over them can be formed from the sample.
"""
import argparse
import json
from pathlib import Path
import re

import netCDF4 as nc
import numpy as np

EDGE = 1  # the outermost row and column, where the species are given by the boundary file


def fields(d, step):
    f = {n: np.asarray(d[n][step], float) for n in ("XLAND", "COSZEN", "QVAPOR", "QCLOUD", "QICE", "THM", "P", "PB", "XLAT",
                                                    "XLONG", "T2", "PBLH", "RAINNCV", "no", "no2")}
    p = f["P"] + f["PB"]
    t = (f["THM"] + 300.0) / (1 + 1.61 * f["QVAPOR"]) * (p / 1e5) ** 0.2857
    es = 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65))
    f["rh"] = f["QVAPOR"] / (0.622 * es / (p - es))
    f["nox"] = 1e3 * (f["no"] + f["no2"])[0]  # ppb
    return f


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("run", type=Path)
    p.add_argument("log", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--steps", default="6,33,60,87,114,141")
    p.add_argument("--per-class", type=int, default=3)
    a = p.parse_args()
    rng = np.random.default_rng(170)
    # (i, j), 0-based, of each tile's first column, and the tile's number
    tiles = {(int(m[2]) - 1, int(m[3]) - 1): int(m[1])
             for m in re.finditer(r"WRF TILE +(\d+) IS +(\d+) IE +\d+ JS +(\d+)", a.log.read_text())}
    classes = {}
    with nc.Dataset(next(a.run.glob("wrfout_d01_*"))) as d:
        d.set_auto_mask(False)
        by_step = {k: fields(d, k) for k in map(int, a.steps.split(","))}
        dt = float(d.DT)
        times = {k: d["Times"][k].tobytes().decode() for k in by_step}
    for step, f in by_step.items():
        sea = f["XLAND"] > 1.5
        ny, nx = sea.shape
        inside = np.zeros((ny, nx), bool)
        inside[EDGE:ny - EDGE, EDGE:nx - EDGE] = True
        median = {s: np.median(f["nox"][inside & (sea == s)]) for s in (False, True)}
        for j, i in np.argwhere(inside):
            key = " ".join(("sea" if sea[j, i] else "land", "day" if f["COSZEN"][j, i] > 0 else "night",
                            "cloud" if (f["QCLOUD"] + f["QICE"])[:, j, i].max() > 1e-6 else "clear",
                            "polluted" if f["nox"][j, i] > median[bool(sea[j, i])] else "clean"))
            if (i, j) in tiles:
                classes.setdefault(key, []).append((step, int(i), int(j)))
    total = sum(map(len, classes.values()))
    sample = []
    for key, members in sorted(classes.items()):
        for m in sorted(rng.choice(len(members), min(a.per_class, len(members)), replace=False)):
            step, i, j = members[m]
            f = by_step[step]
            sample.append({"name": f"s{step}_i{i}_j{j}", "step": step, "i": i, "j": j, "tile": tiles[i, j],
                           "class": key,
                           "class_share": len(members) / total, "time_utc": times[step],
                           **{k: round(float(f[v][j, i]), 4) for k, v in (("lat", "XLAT"), ("lon", "XLONG"),
                              ("coszen", "COSZEN"), ("t2_k", "T2"), ("pblh_m", "PBLH"), ("rainncv_mm", "RAINNCV"),
                              ("nox_ppb", "nox"))},
                           "levels_rh_above_80": int((f["rh"][:, j, i] > 0.8).sum()),
                           "levels_rh_above_40": int((f["rh"][:, j, i] > 0.4).sum())})
    a.out.write_text(json.dumps({"dt": dt, "nx": nx, "ny": ny, "tiles": len(tiles), "columns": sample}, indent=1) + "\n")
    for key, members in sorted(classes.items()):
        print(f"{key:28s} {100 * len(members) / total:5.1f} % of the interior tiles' first columns")
    print(f"{len(sample)} columns; ESM_DUMP_CALLS={dump_calls(sample, len(tiles))}")


def dump_calls(sample, tiles):
    """The calls of the dump hooks that hold the sample. The hooks count one call per tile and step; those in
    dry_dep_driver start at step 3."""
    calls = set()
    for c in sample:
        calls |= {(c["step"] - 1) * tiles + c["tile"], (c["step"] - 3) * tiles + c["tile"]}
    return ",".join(map(str, sorted(calls)))


if __name__ == "__main__":
    main()
