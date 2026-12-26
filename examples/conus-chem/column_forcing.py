"""The forcing, start state and end state of every column of the grid at every step, from a WRF-Chem run with
ESM_COLUMNS set (wrf-columns.patch), under the names of the column case's variables.

  column_forcing.py <run directory> <case> <WRF source> <out dir> [--check <requests.jsonl> <sample.json>]

Writes NetCDF files with the dimensions step, south_north, west_east, then lev (or lev_nodes, one more), bin and comp,
so that one column's values at one step lie together, in the order in which a run_plan request gives them:

  forcing.nc  the parameters. Those that never change have no step dimension; those of the whole grid no horizontal one.
  start.nc    the states at the start of each step (WRF-Chem's, at the chemistry's entry)
  end.nc      the same states at the end of the step's chemistry (WRF-Chem's), the reference

WRF-Chem starts dry deposition and vertical mixing at step 3, so the first record is step 3 (the files' attribute
first_step); record n is step first_step + n. --check compares the columns of column_requests.py's requests made from
the same run and stops at the first value that is not the same.
"""
import argparse
import json
from pathlib import Path
import sys

import netCDF4 as nc
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "validation/wrfchem-column/multistep"), str(ROOT / "examples/chem-column"), str(ROOT / "tools")]
from column_requests import USGS  # noqa: E402
import extract_forcing as ef  # noqa: E402
import msrun  # noqa: E402
import stepdata as sd  # noqa: E402

FIRST = 3
SURFACE = {"gsw": "gsw", "tsk": "tsk", "ust": "ust", "rmol": "rmol", "znt": "znt", "raincv": "raincv", "rainncv": "rainncv"}
HEADER = np.dtype([("name", "S16"), ("b", "<i4", 6)])


def records(path, nx, ny):
    """One step's records, put together over tiles and columns: name -> (south_north, west_east, lev)."""
    raw, at, out = np.fromfile(path, dtype=np.uint8), 0, {}
    while at < len(raw):
        h = np.frombuffer(raw, HEADER, 1, at)[0]
        i1, i2, k1, k2, j1, j2 = (int(b) for b in h["b"])
        shape = (j2 - j1 + 1, k2 - k1 + 1, i2 - i1 + 1)
        x = np.frombuffer(raw, "<f4", int(np.prod(shape)), at + HEADER.itemsize).reshape(shape)
        at += HEADER.itemsize + x.nbytes
        name = h["name"].decode().strip()
        if name not in out:
            out[name] = np.full((ny, nx, shape[1]), np.nan, np.float32)
        out[name][j1 - 1:j2, i1 - 1:i2] = x.transpose(0, 2, 1)
    return out


def states(rec, where, names, mw, conv):
    col = lambda c: rec[f"{where}_{names.index(c) + 2}"].astype(float)  # noqa: E731
    out = {f"CBMZColumn.{sp}": col(c) * conv for sp, c in sd.KPP2CHEM.items() if c in names}
    out.update({f"CBMZColumn.{sp}": rec[f"{sp.lower()}_{where}"].astype(float) * conv for sp in sd.KPP_ONLY})
    bins = [f"{b:02d}" for b in range(1, 9)]
    out["Aerosol.r"] = np.stack([np.stack([col(f"{cn}_a{b}") / (sd.FAN * 1e6 * mw[c]) for c, cn in enumerate(sd.COMPS)], -1)
                                 for b in bins], -2)
    out["Aerosol.n"] = np.stack([col(f"num_a{b}") / sd.FAN for b in bins], -1)
    for name, cn in (("Aerosol.water_out", "water"), ("Aerosol.hysw_out", "hysw")):
        out[name] = np.stack([col(f"{cn}_a{b}") / (sd.FAN * 1e6 * 18.016) for b in bins], -1)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for n in ("run", "case", "wrf", "out"):
        p.add_argument(n, type=Path)
    p.add_argument("--check", nargs=2, type=Path, metavar=("REQUESTS", "SAMPLE"))
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    hist = nc.Dataset(next(a.run.glob("wrfout_d01_*")))
    hist.set_auto_mask(False)
    names, mw = ef.chem_names(a.wrf / "Registry/registry.chem"), msrun.case_mw(a.case)
    steps = len(list(a.run.glob("columns/columns_*.bin")))
    nlev, ny, nx = hist["THM"].shape[1:]
    grid = {"south_north": ny, "west_east": nx}
    extra = {"lev": nlev, "lev_nodes": nlev + 1, "bin": 8, "comp": 10}
    files = {}
    for f in ("forcing", "start", "end"):
        files[f] = d = nc.Dataset(a.out / f"{f}.nc", "w")
        for n, size in {"step": steps - FIRST + 1, **grid, **extra}.items():
            d.createDimension(n, size)
        d.createVariable("step", "i4", ("step",))
        d["step"][:] = np.arange(FIRST, steps + 1)
        d.step_s = float(hist.DT)
        d.setncattr("first_step", np.int32(FIRST))
        d.setncattr("records", f"record 0 is WRF-Chem's chemistry step {FIRST}, record n is step {FIRST} + n")
        d.setncattr("description", "WRF-Chem chem_opt 170, examples/conus-chem; names, units and order of the column case")

    def put(f, name, x, step=None, where=("south_north", "west_east")):
        d = files[f]
        if name not in d.variables:
            rest = x.shape[len(where):]
            dims = {(): (), (nlev,): ("lev",), (nlev + 1,): ("lev_nodes",), (nlev, 8): ("lev", "bin"),
                    (nlev, 8, 10): ("lev", "bin", "comp")}[rest]
            full = (("step",) if step is not None else ()) + where + dims
            single = x.dtype == np.float32
            chunks = tuple(1 if n == "step" else len(d.dimensions[n]) for n in full) or None
            d.createVariable(name, "f4" if single else "f8", full, chunksizes=chunks, fill_value=False)
        d[name][... if step is None else step] = x

    fixed = {n: hist[n][0] for n in ("PB", "PHB", "MUB", "ZNW", "C1H", "C2H")}
    pb, phb = (np.moveaxis(fixed[n], 0, -1).astype(float) for n in ("PB", "PHB"))
    eta, c1h, c2h, mub = (fixed[n].astype(float) for n in ("ZNW", "C1H", "C2H", "MUB"))
    lu = hist["IVGTYP"][0]
    put("forcing", "Geo.eta_w_in", eta, where=())
    put("forcing", "Geo.c1h", c1h, where=())
    put("forcing", "Geo.c2h", c2h, where=())
    put("forcing", "EqAtmChemScm.p_top", np.asarray(float(hist["P_TOP"][0])), where=())
    put("forcing", "CBMZColumn.iseason", np.asarray(1.0), where=())
    put("forcing", "Geo.p_b_in", pb)
    put("forcing", "Geo.phi_b_in", phb)
    put("forcing", "Geo.alpha_b_in", -np.diff(phb) / np.diff(eta) / (c1h * mub[..., None] + c2h))
    put("forcing", "EqAtmChemScm.mu_b", mub)
    put("forcing", "CBMZColumn.lu", lu.astype(float))
    put("forcing", "CBMZColumn.iland", np.asarray(USGS, float)[lu - 1])

    check = {}
    if a.check:
        sample = json.loads(a.check[1].read_text())["columns"]
        for line, c in zip(a.check[0].open(), sample):
            check.setdefault(c["step"], []).append((c, json.loads(line)["values"]))
    compared = 0
    for s in range(FIRST, steps + 1):
        rec = records(a.run / f"columns/columns_{s}.bin", nx, ny)
        h = {n: hist[n][s] for n in ("THM", "QVAPOR", "QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP", "PH", "W", "MU")}
        up = lambda n: np.moveaxis(h[n], 0, -1)  # noqa: E731, B023
        now = {"theta_m": up("THM").astype(float) + sd.T0, "phi_p": up("PH"), "w": up("W")[..., :-1], "mu_p": h["MU"],
               "alt_wrf": rec["alt"], **{q: up(n) for q, n in (("qv", "QVAPOR"), ("qc", "QCLOUD"), ("qr", "QRAIN"),
                                                               ("qi", "QICE"), ("qs", "QSNOW"), ("qg", "QGRAUP"))},
               **{n: rec[r][..., 0] for n, r in SURFACE.items()}}
        now["exch_h"] = rec["ekmfull"]
        now = {f"EqAtmChemScm.{n}": x for n, x in now.items()}
        now["AerChem.aer_res"] = rec["aer_res"][..., 0]
        now.update({f"CBMZColumn.{j}": rec[j] / np.float32(60) for j in sd.PHOTO})
        now.update({f"Anthro.E_{e}": rec[f"emis_{sd.pe(f'e_{e}')}"][..., 0] for e in sd.GAS_FIELDS})
        now.update({f"Aer.E_{e}": rec[f"emis_{sd.pe(f'e_{e}')}"][..., 0] for e in sd.AER_FIELDS})
        julday = rec["ijulian"][0, 0, 0]
        conv = 1e-6 * sd.DENS2CON_A * rec["rho"].astype(float)
        start, end = (states(rec, w, names, mw, conv) for w in ("start", "end"))
        now["Aerosol.hysw"] = start["Aerosol.hysw_out"]
        for name, x in now.items():
            put("forcing", name, x, s - FIRST)
        put("forcing", "CBMZColumn.julday", julday, s - FIRST, where=())
        for f, x in (("start", start), ("end", end)):
            for name, y in x.items():
                put(f, name, y, s - FIRST)
        for c, want in check.get(s, []):
            for name, x in want.items():
                if name in now or name in start:
                    mine = (now if name in now else start)[name][c["j"], c["i"]]
                elif name == "CBMZColumn.julday":
                    mine = julday
                else:
                    v = files["forcing"][name][...]
                    mine = v if v.ndim < 2 else v[c["j"], c["i"]]
                if not np.array_equal(np.asarray(mine, float), np.asarray(x, float)):
                    d = np.abs(np.asarray(mine, float) - np.asarray(x, float)).max()
                    raise SystemExit(f"{c['name']} {name}: not the request's value, by up to {d:.3e}")
            compared += 1
    for d in files.values():
        d.close()
    if a.check:
        print(f"{compared} columns equal their requests")
    for f in files:
        print(f"{f}.nc {(a.out / f'{f}.nc').stat().st_size / 1e6:.0f} MB")


if __name__ == "__main__":
    main()
