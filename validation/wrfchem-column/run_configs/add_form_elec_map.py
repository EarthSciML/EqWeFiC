"""Add MOSAIC's per-sub-step form_electrolytes to a run configuration (EqWeFiC branch
substep-form-electrolytes).

usage: python3 add_form_elec_map.py <run config .run.json> [<run config> ...]

For each run configuration (edited in place, idempotent):
  - adds the map operator "form_elec" (Aerosol.r and the three volatile gases set to the totals and
    gases form_electrolytes leaves, couplings/eqatmchem_scm_aerosol.esm's Aerosol.r_formed,
    hno3_formed, hcl_formed, nh3_formed);
  - adds the node {"id": "form_electrolytes", "map": "form_elec"} to the subcycle "astem_substeps",
    right after its "astem" leaf (as WRF calls form_electrolytes after every ASTEM sub-step);
  - binds the ASTEM sub-step length to the solid-evaporation cap: "bind_dt": {"Rates.dt_sub": "node"}
    on the "astem" leaf of astem_substeps (the leaf's interval, i.e. the sub-step h). The binding is on
    the leaf, not on the operator "astem": the planner (EarthSciIntegrator d1cadca) writes a leaf's own
    bind_dt into the plan but drops a term operator's, so an operator-level binding is never applied.
  - (2026-12-08, EqWeFiC mesa-update-restart, the user's decision) adds the map operator "phase_jsolid"
    (Aerosol.phase_solid_sub <- Rates.route_solid) and its node right after the subcycle's "tiny_seed" node
    (or right before the "astem" leaf if there is none): the held sub-step phase, written at the state the
    sub-step's fluxes are formed at. Aerosol.fe_jp reads it, so form_electrolytes after the sub-step uses the
    phase the sub-step integrated with (WRF's jphase), not the phase at the map's own state. A config that
    applies form_elec without it would get form_electrolytes(jtotal) everywhere (phase_solid_sub's default 0).
    Skipped, with a note, when the case's model has no Aerosol.phase_solid_sub (a case built before that branch).
  - (2026-12-08, EqWeFiC mixed-solid-reform) when the model also has Aerosol.phase_mix_sub, the same map writes
    Aerosol.phase_mix_sub <- Rates.route_mix (the sections the sub-step integrates on the mixed route) and
    Aerosol.r_solid <- Aerosol.r_solid_start (their solid phase at the sub-step's start, which the ASTEM leaf then
    advances with the solid fluxes): form_electrolytes after the sub-step re-forms each phase of those sections
    before the total, as WRF-Chem does for jphase = jtotal.
The model edits come from add_substep_form_electrolytes.py, which the case must have had applied.
"""
import json
import sys

OP = {"map": {"Aerosol.r": "Aerosol.r_formed",
              "CBMZColumn.HNO3": "Aerosol.hno3_formed",
              "CBMZColumn.HCl": "Aerosol.hcl_formed",
              "CBMZColumn.NH3": "Aerosol.nh3_formed"}}
NODE = {"id": "form_electrolytes", "map": "form_elec"}
PHASE_OP = {"map": {"Aerosol.phase_solid_sub": "Rates.route_solid"}}
PHASE_NODE = {"id": "phase_jsolid", "map": "phase_jsolid"}
MIX_MAP = {"Aerosol.phase_mix_sub": "Rates.route_mix", "Aerosol.r_solid": "Aerosol.r_solid_start"}


def case_has(run_path, var="phase_solid_sub"):
    """True when the model the run config names holds Aerosol.<var>."""
    from pathlib import Path
    d = json.load(open(run_path))
    model = Path(run_path).parent / d["model"]
    try:
        a = json.load(open(model))["models"]["Aerosol"]
    except (OSError, KeyError):
        return False
    return var in a.get("variables", {})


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


for path in sys.argv[1:]:
    d = json.load(open(path))
    ops = d["operators"]
    ops["form_elec"] = OP
    ob = ops["astem"].get("bind_dt", {})
    ob.pop("Rates.dt_sub", None)          # an earlier version of this script put it here
    if not ob:
        ops["astem"].pop("bind_dt", None)
    sub = find(d["schedule"], lambda n: n.get("id") == "astem_substeps")
    if sub is None:
        sys.exit(f"{path}: no node astem_substeps")
    seq = sub["subcycle"]["sequence"]
    seq[:] = [n for n in seq if n.get("id") != NODE["id"]]
    ia = [i for i, n in enumerate(seq) if n.get("leaf") == "astem"]
    if len(ia) != 1:
        sys.exit(f"{path}: expected one astem leaf in astem_substeps, found {len(ia)}")
    seq[ia[0]].setdefault("bind_dt", {})["Rates.dt_sub"] = "node"
    seq.insert(ia[0] + 1, dict(NODE))
    seq[:] = [n for n in seq if n.get("id") != PHASE_NODE["id"]]
    if case_has(path):
        ops["phase_jsolid"] = json.loads(json.dumps(PHASE_OP))
        if case_has(path, "phase_mix_sub"):
            ops["phase_jsolid"]["map"].update(MIX_MAP)
        it = [i for i, n in enumerate(seq) if n.get("id") == "tiny_seed"]
        at = it[0] + 1 if it else next(i for i, n in enumerate(seq) if n.get("leaf") == "astem")
        seq.insert(at, dict(PHASE_NODE))
    else:
        ops.pop("phase_jsolid", None)
        print(f"note {path}: the model has no Aerosol.phase_solid_sub; phase_jsolid not added")
    with open(path, "w") as f:
        json.dump(d, f, indent=1, ensure_ascii=False)
    print("ok", path)
