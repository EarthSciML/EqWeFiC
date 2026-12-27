"""Write the `run_plan --serve` requests of a sample of the grid's columns (sample_columns.py), from the dumps of a
WRF-Chem run whose tiles' first columns are the sample.

  column_requests.py <sample.json> <run directory> <case> <WRF source> <out.jsonl> --mode wrf-chem|tolerance [--step-s 60]

Each request starts a column from WRF-Chem's state at the step's start, with that step's forcing, as
validation/wrfchem-column/multistep/msrun.py does for the single column. It adds what changes from one column of a
grid to the next and is constant in that one: the base state, the hybrid coordinate, land use, the day of the year
and convective rain. <out.jsonl>.npz keeps WRF-Chem's state at the end of each step.
"""
import argparse
import json
import os
from pathlib import Path
import sys

import netCDF4 as nc
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
# module_dep_simple.F's luse2usgs: the USGS category it takes for each MODIS category in the dry deposition
USGS = (14, 13, 12, 11, 15, 8, 9, 10, 10, 7, 17, 4, 1, 5, 24, 19, 16, 21, 22, 23)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("sample", type=Path)
    p.add_argument("run", type=Path)
    p.add_argument("case", type=Path)
    p.add_argument("wrf", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--step-s", type=float, help="the plan's chemistry step, if it is not WRF-Chem's time step: rain is "
                   "given per step, and the end states are then not comparable")
    p.add_argument("--mode", choices=["wrf-chem", "tolerance"], required=True)
    a = p.parse_args()
    if a.mode == "wrf-chem":
        os.environ.update(MSRUN_CARRY_WATER="1", MSRUN_CARRY_HYSW="1")
    sys.path[:0] = [str(ROOT / "validation/wrfchem-column/multistep"), str(ROOT / "examples/chem-column")]
    import extract_forcing as ef
    import msrun
    import stepdata as sd

    sample = json.loads(a.sample.read_text())
    tiles = sample["tiles"]
    hist = nc.Dataset(next(a.run.glob("wrfout_d01_*")))
    hist.set_auto_mask(False)
    names = ef.chem_names(a.wrf / "Registry/registry.chem")
    rows = {sp: ef.kpp_index(next((a.wrf / "chem").rglob("module_kpp_cbmz_mosaic_Parameters.f90")), sp)
            for sp in sd.KPP_ONLY}
    here, cache = {}, {}

    # stepdata reads one column's dumps and history; point it at the sample's column in hand
    def dump(process, step, dumps=None):
        key = (process, step)
        if key not in cache:
            # stepdata names the call of a run with one tile; each hook counts one call per tile
            call = (step - 1) * tiles + here["tile"]
            v = ef.load(f"{a.run}/dumps/esm_dump_{process}_{call}.json")["vars"]
            if "it" in v and (int(v["it"]), int(v["jt"])) != (here["i"] + 1, here["j"] + 1):
                raise SystemExit(f"{process} call {call} is column {v['it']}, {v['jt']}, not {here}")
            cache[key] = v
        return cache[key]

    def frame(name, step, path=None):
        x = np.asarray(hist[name][step], float)
        return x[..., here["j"], here["i"]] if x.ndim >= 2 else x
    sd.dump, sd.frame, sd.wrf = dump, frame, lambda path=None: hist
    sd.names, sd._kpp_rows = lambda: names, lambda: rows

    mw = msrun.case_mw(a.case)
    ends = {}
    with open(a.out, "w") as f:
        for c in sample["columns"]:
            here.update(i=c["i"], j=c["j"], tile=c["tile"])
            cache.clear()
            k = c["step"]
            v = msrun.start_values(k, msrun.wrf_start(k, mw), mw, msrun.CARRY_HYSW or msrun.case_has_hysw_out(a.case))
            eta, phb, c1h, c2h = (frame(n, k) for n in ("ZNW", "PHB", "C1H", "C2H"))
            mub = float(frame("MUB", k))
            category = int(frame("IVGTYP", k))
            v.update({
                "Geo.eta_w_in": eta.tolist(), "Geo.phi_b_in": phb.tolist(), "Geo.p_b_in": frame("PB", k).tolist(),
                # as the single column's: the inverse density whose hydrostatic integral is the base geopotential
                "Geo.alpha_b_in": (-np.diff(phb) / np.diff(eta) / (c1h * mub + c2h)).tolist(),
                "Geo.c1h": c1h.tolist(), "Geo.c2h": c2h.tolist(),
                # the biogenic emission reads its USGS table with the MODIS category itself (README)
                "CBMZColumn.lu": float(category), "CBMZColumn.iland": float(USGS[category - 1]), "CBMZColumn.iseason": 1.0,
                "CBMZColumn.julday": float(dump("emissions", k)["julday"]),
                "EqAtmChemScm.raincv": float(frame("RAINCV", k))})
            for name in ("EqAtmChemScm.rainncv", "EqAtmChemScm.raincv"):
                v[name] *= (a.step_s or sample["dt"]) / sample["dt"]
            f.write(json.dumps({"values": v, "json": f"out_{c['name']}.json"}) + "\n")
            end = msrun.wrf_end(k, mw)
            ends.update({f"{c['name']}|gas_{s}": x for s, x in end["gas"].items()})
            ends.update({f"{c['name']}|{s}": end[s] for s in ("r", "n", "water")}, **{f"{c['name']}|conv": sd.conv_of(k)})
    np.savez_compressed(f"{a.out}.npz", **ends)
    print(f"{a.out}: {len(sample['columns'])} requests")


if __name__ == "__main__":
    main()
