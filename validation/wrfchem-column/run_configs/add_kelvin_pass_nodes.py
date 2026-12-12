"""Run-config nodes for WRF-Chem's fixed Kelvin procedure and the stored-water diagnostic (EqWeFiC branch
kelvin-onepass-water-diag).

usage: python3 add_kelvin_pass_nodes.py --mode wrf|tol <run config .run.json> [<run config> ...]

Each run configuration is edited in place; idempotent.

--mode wrf (WRF-Chem rule, e.g. mx_w.run.json):
  - the main model file (eqatmchem_scm_aerosol.esm); the operator "kelvin" declares
    "mapped": ["Kelvin.aw"] (EarthSciIntegrator D200: maps provide the unknown, no Kelvin solve); map operators:
      kelvin_start {"Kelvin.aw": "Ps.aw_start"}  (aerosol_phase_state's start, ah2o_a = rh)
      kelvin_pass  {"Kelvin.aw": "Ps.aw_pass"}   (one pass of its Kelvin loop);
  - in the subcycle astem_substeps the solve node kelvin_solve is replaced by the map nodes
    kelvin_start, kelvin_pass_01 ... kelvin_pass_10 (the Fortran's at most ten updates; a pass after the
    loop has stopped changes nothing), all before tiny_seed, so they lead every sub-step (D196);
  - water_diag = {"Aerosol.water_out": "Aerosol.water_rsub_zsr"}, its node water_out moved from the end of
    the step into astem_substeps right after tiny_seed: the value kept is the last sub-step's start, the
    water WRF-Chem stores.
--mode tol (accuracy tolerance, e.g. mx_tol1e-4_w.run.json):
  - the Kelvin solve kept; water_diag = {"Aerosol.water_out": "Aerosol.water_rsub_zsr"} with its node
    water_out at the end of the step (added there if missing).
The case needs Aerosol.water_out (the multi-step case's zero-tendency diagnostic state).
"""
import argparse
import json

NPASS = 10
WATER_OP = {"map": {"Aerosol.water_out": "Aerosol.water_rsub_zsr"}}
WATER_NODE = {"id": "water_out", "map": "water_diag"}
NOTE = {"wrf": " KELVIN AND WATER (EqWeFiC kelvin-onepass-water-diag): WRF-Chem's fixed Kelvin procedure instead of "
               "the Kelvin solve (D200: the kelvin operator's unknown Kelvin.aw mapped; maps kelvin_start and ten kelvin_pass at "
               "each ASTEM sub-step's start), and the stored-water diagnostic Aerosol.water_rsub_zsr written right "
               "after the tiny seed in every sub-step, so the last sub-step's start is kept, as WRF-Chem's water_a.",
        "tol": " WATER (EqWeFiC kelvin-onepass-water-diag): the end-of-step water diagnostic is "
               "Aerosol.water_rsub_zsr (ZSR water of the liquid electrolytes, 0 in all-solid sections)."}


def find(n, pred):
    if isinstance(n, dict):
        if pred(n):
            return n
        for v in n.values():
            r = find(v, pred)
            if r is not None:
                return r
    elif isinstance(n, list):
        for v in n:
            r = find(v, pred)
            if r is not None:
                return r
    return None


def drop_ids(n, ids):
    """Remove every node whose id is in ids from every sequence under n."""
    if isinstance(n, dict):
        for k, v in n.items():
            if k == "sequence" and isinstance(v, list):
                v[:] = [x for x in v if not (isinstance(x, dict) and x.get("id") in ids)]
            drop_ids(v, ids)
    elif isinstance(n, list):
        for v in n:
            drop_ids(v, ids)


ap = argparse.ArgumentParser()
ap.add_argument("--mode", required=True, choices=["wrf", "tol"])
ap.add_argument("configs", nargs="+")
a = ap.parse_args()
pass_ids = [f"kelvin_pass_{i:02d}" for i in range(1, NPASS + 1)]
for path in a.configs:
    d = json.load(open(path))
    ops = d["operators"]
    ops["water_diag"] = dict(WATER_OP)
    drop_ids(d["schedule"], {"water_out"})
    sub = find(d["schedule"], lambda n: n.get("id") == "astem_substeps")
    if sub is None:
        raise SystemExit(f"{path}: no node astem_substeps")
    seq = sub["subcycle"]["sequence"]
    if a.mode == "wrf":
        d["model"] = "eqatmchem_scm_aerosol.esm"
        ops["kelvin"] = {"select": {"components": "Kelvin"}, "mapped": ["Kelvin.aw"]}
        ops["kelvin_start"] = {"map": {"Kelvin.aw": "Ps.aw_start"}}
        ops["kelvin_pass"] = {"map": {"Kelvin.aw": "Ps.aw_pass"}}
        ids = {"kelvin_solve", "kelvin_start", *pass_ids}
        first = next((i for i, n in enumerate(seq) if n.get("id") in ids), 0)
        seq[:] = [n for n in seq if n.get("id") not in ids]
        seq[first:first] = [{"id": "kelvin_start", "map": "kelvin_start"}] + \
                           [{"id": p, "map": "kelvin_pass"} for p in pass_ids]
        it = [i for i, n in enumerate(seq) if n.get("id") == "tiny_seed"]
        if len(it) != 1:
            raise SystemExit(f"{path}: expected one tiny_seed node in astem_substeps")
        seq.insert(it[0] + 1, dict(WATER_NODE))
    else:
        if not any(n.get("id") == "kelvin_solve" for n in seq):
            raise SystemExit(f"{path}: tolerance mode expects the Kelvin solve node kelvin_solve")
        d["schedule"]["sequence"].append(dict(WATER_NODE))
    note = NOTE[a.mode]
    if note not in d.get("description", ""):
        d["description"] = d.get("description", "") + note
    with open(path, "w") as f:
        json.dump(d, f, indent=1, ensure_ascii=False)
    print("ok", a.mode, path)
