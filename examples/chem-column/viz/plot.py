#!/usr/bin/env python3
"""Figures of the comparison (run after compare.py).

  plot.py <build dir> [<compare>]

Reads <build>/<compare>/{free-wrf-chem,free-tolerance}.csv and reset-*-steps.csv (default compare; compare-xla
for the XLA compiler's runs) and writes PNG figures to <build>/<compare>/figures:
  gases-column.png, gases-surface.png   key gases over the 430 minutes, WRF-Chem and both free runs
  aerosol-column.png                    aerosol burden by species
  sections-column.png                   dry aerosol burden by size section
  relative-error.png                    relative error of the free runs, gases and gas-plus-particle totals (column)
  reset.png                             reset-run error per step, in units of WRF-Chem's one-step change
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

WRF = "#191919"
RUNS = {"free-wrf-chem": ("EqWeFiC, WRF-Chem rule", "#257de0"), "free-tolerance": ("EqWeFiC, tolerance", "#f47230")}
RESET = {"reset-wrf-chem": ("WRF-Chem rule", "#257de0"), "reset-tolerance": ("tolerance", "#f47230")}
GASES = [("O3", "ozone"), ("NO", "nitric oxide"), ("NO2", "nitrogen dioxide"), ("HNO3", "nitric acid"),
         ("NH3", "ammonia"), ("H2SO4", "sulfuric acid"), ("SO2", "sulfur dioxide"), ("HCHO", "formaldehyde"),
         ("ISOP", "isoprene")]
AEROSOL = [("SO4", "sulfate"), ("NO3", "nitrate"), ("NH4", "ammonium"), ("Cl", "chloride"), ("Na", "sodium"),
           ("OC", "organic carbon"), ("BC", "black carbon"), ("OIN", "other inorganic"), ("H2O", "aerosol water")]
TOTALS = [("TNH", "ammonia + ammonium"), ("TNO3", "nitric acid + nitrate"), ("TSO4", "sulfuric acid + sulfate"),
          ("TCl", "hydrogen chloride + chloride")]
RESET_Q = [("NH3", "ammonia"), ("HNO3", "nitric acid"), ("H2SO4", "sulfuric acid"), ("SO4", "sulfate"),
           ("NO3", "nitrate"), ("NH4", "ammonium"), ("TNH", "ammonia + ammonium"), ("TNO3", "nitric acid + nitrate")]


def read_free(path):
    d = defaultdict(lambda: ([], [], []))
    if not path.exists():
        return None
    with open(path) as f:
        for row in csv.DictReader(f):
            t, o, w = d[(row["quantity"], row["where"])]
            t.append(int(row["minute"])); o.append(float(row["ours"])); w.append(float(row["wrf_chem"]))
    return {k: tuple(np.array(x) for x in v) for k, v in d.items()}


def style(ax):
    ax.grid(True, color="#e5e5e5", linewidth=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8)


def panels(n, ncol=3):
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(4.0 * ncol, 2.6 * nrow), squeeze=False, sharex=True)
    for ax in axs.flat[n:]:
        ax.set_visible(False)
    return fig, list(axs.flat)


def timeseries(free, items, where, unit, title, out):
    fig, axs = panels(len(items))
    for ax, (q, name) in zip(axs, items):
        drawn = False
        for run, (label, color) in RUNS.items():
            if free.get(run) is None or (q, where) not in free[run]:
                continue
            t, o, w = free[run][(q, where)]
            if not drawn:
                ax.plot(t, w, color=WRF, linewidth=2, label="WRF-Chem")
                drawn = True
            ax.plot(t, o, color=color, linewidth=1.2, linestyle="--" if "tolerance" in run else "-", label=label)
        ax.set_title(name, fontsize=9)
        ax.set_ylabel(unit, fontsize=8)
        style(ax)
    for ax in list(axs)[-3:]:
        ax.set_xlabel("minutes after 1997-06-20 12 UTC", fontsize=8)
    handles, labels = next(a for a in axs if a.get_lines()).get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=9, frameon=False)
    fig.suptitle(title, fontsize=10, y=1.05)
    fig.tight_layout()
    fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.close(fig)


def relative_error(free, out):
    items = GASES[:6] + TOTALS
    fig, axs = panels(len(items))
    for ax, (q, name) in zip(axs, items):
        for run, (label, color) in RUNS.items():
            if free.get(run) is None or (q, "column") not in free[run]:
                continue
            t, o, w = free[run][(q, "column")]
            ax.plot(t, (o - w) / np.maximum(np.abs(w), 1e-3 * np.max(np.abs(w))), color=color, linewidth=1.2,
                    linestyle="--" if "tolerance" in run else "-", label=label)
        ax.axhline(0, color="#999999", linewidth=0.6)
        ax.set_title(name, fontsize=9)
        ax.set_ylabel("relative error", fontsize=8)
        style(ax)
    for ax in list(axs)[-3:]:
        ax.set_xlabel("minutes after 1997-06-20 12 UTC", fontsize=8)
    handles, labels = next(a for a in axs if a.get_lines()).get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=9, frameon=False)
    fig.suptitle("Free runs: column relative error against WRF-Chem", fontsize=10, y=1.05)
    fig.tight_layout()
    fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.close(fig)


def reset(cdir, out):
    data = {}
    for run in RESET:
        p = cdir / f"{run}-steps.csv"
        if p.exists():
            d = defaultdict(lambda: ([], []))
            with open(p) as f:
                for row in csv.DictReader(f):
                    k, a = d[row["quantity"]]
                    k.append(int(row["step"])); a.append(float(row["absolute"]))
            data[run] = d
    if not data:
        return
    fig, axs = panels(len(RESET_Q), ncol=4)
    for ax, (q, name) in zip(axs, RESET_Q):
        for run, (label, color) in RESET.items():
            if run in data and q in data[run]:
                k, a = data[run][q]
                ax.semilogy(k, np.maximum(a, 1e-8), color=color, linewidth=0.9, label=label)
        ax.set_title(name, fontsize=9)
        ax.set_ylabel("|error| / step change", fontsize=8)
        style(ax)
    for ax in list(axs)[-4:]:
        ax.set_xlabel("chemistry step", fontsize=8)
    handles, labels = next(a for a in axs if a.get_lines()).get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=9, frameon=False)
    fig.suptitle("Reset runs: column error of each step, summed over levels, in units of WRF-Chem's change over the "
                 "step", fontsize=10, y=1.05)
    fig.tight_layout()
    fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.close(fig)


def main():
    cdir = Path(sys.argv[1]).resolve() / (sys.argv[2] if len(sys.argv) > 2 else "compare")
    fdir = cdir / "figures"
    fdir.mkdir(exist_ok=True)
    free = {run: read_free(cdir / f"{run}.csv") for run in RUNS}
    timeseries(free, GASES, "column", "ppbv", "Free runs: column-mean mixing ratio (air-mass weighted)",
               fdir / "gases-column.png")
    timeseries(free, GASES, "surface", "ppbv", "Free runs: lowest level", fdir / "gases-surface.png")
    timeseries(free, AEROSOL, "column", "ug m-2", "Free runs: aerosol burden by species", fdir / "aerosol-column.png")
    timeseries(free, [(f"dry_s{s}", f"section {s}") for s in range(1, 9)], "column", "ug m-2",
               "Free runs: dry aerosol burden by size section", fdir / "sections-column.png")
    relative_error(free, fdir / "relative-error.png")
    reset(cdir, fdir / "reset.png")
    print(f"figures in {fdir}")


if __name__ == "__main__":
    main()
