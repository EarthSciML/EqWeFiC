#!/usr/bin/env python3
"""Tolerance-mode schedule of the MOSAIC column: no WRF-Chem per-sub-step phase bookkeeping (idempotent).

usage: tolerance_schedule.py <in run.json> <out run.json> [--mesa relax|newton] [--mesa-residual R]

On a config whose `astem_substeps` subcycle has a `tolerance` (set_tolerance_mode.py's), for a case whose model
has Aerosol.substep_phase_held = 0 (set_case_mode.py tolerance):
  - drops the maps that hold the ASTEM sub-step's phase from the sub-step's start: phase_jsolid (route and solid
    phase), mesa_restart (the phase update's MESA restart from them), phase_update (the post-sub-step phase
    branch held for the next sub-step) and, at the ASTEM entry, phase_release and jhyst_store, which only serve
    phase_update. The phase is then the state's at every evaluation (Ps.path = aerosol_phase_state's decision).
  - writes the stored aerosol water (the map water_diag into Aerosol.water_out) once, after the last sub-step, instead
    of in every sub-step, and drops the map water_phase that corrected it there. The end states keep the same bytes.
  - --mesa newton: every MESA solve node is the bounded semismooth Newton of the complementarity problem
    (0 <= e_salt <= e_salt_max, S - 1 <= 0 off the bound, one of them active), per section (block_lu, step_scope
    block), scaled by Mesa.salt_scale, converged to --mesa-residual (default 1e-10), warm start previous.
    The solve after each sub-step (mesa_phase) has `newton.chord: "subcycle"`: the iteration keeps its last formed
    Jacobian, also from one sub-step to the next, while each full step at least halves the residual, so every solve
    still converges to the same residual. If it does not converge, its `recover` rung is the pseudo-time iteration
    of the other two solves.
    Where the case's unknown is each solid salt as a fraction of the most the section can form (Mesa.x_salt,
    couplings/mosaic_mesa_salt_fraction.esm; set_case_mode.py tolerance), the solves name that unknown, and the map
    solid_salts after each of them hands on the amount: Mesa.e_salt = Mesa.e_salt_solved (x_salt e_salt_max). The
    gas-particle exchange then changes the totals at a fixed solid amount, not at a fixed fraction.
  - the solves before the sub-steps (mesa_entry, mesa_solve) use pseudo-time continuation (`method.ptc`, step_limit
    1/16) to the same residual instead of Newton, whose mesa_entry stopped at step 23 of the free run.
    With MESA's shared-ion limits (a case whose model mounts MesaIon, set_case_mode.py tolerance) the solve also
    finds the multipliers MesaIon.ion_mult, its residual is ln S at the floored liquid less the multipliers
    (model_edits/add_mesa_shared_ion.py), and the method differs in two ways:
      * `newton.shift: 1` (EarthSciIntegrator decision D235): each section's Newton system gets a diagonal shift on
        its free rows equal to its largest residual relative to its box width. Letovicite is ammonium sulfate plus
        ammonium bisulfate, so where all three are free their three rows of the Newton matrix are dependent (the
        exchange +AS +AB -letovicite leaves the liquid unchanged) and plain Newton takes a step of order 1e12 that
        the box projection turns into an overdraw of the section's ammonium (reset step 1 of the chem-column
        example). The shifted step moves along that exchange by a bounded amount, in the direction of decreasing
        Gibbs energy, until one salt reaches a bound; the shift vanishes with the residual, so the converged answer
        is the same to the solve's tolerance.
      * the scale of the unknown is a constant, SHARED_ION_SCALE = 1e-3 per unit ln S, not
        Mesa.salt_scale: the scale sets which branch of the min-map min(E, -scale * g) the iteration takes, and with
        the salt totals as the scale a salt whose ln S is off by order one is sent to its bound (all or nothing), and
        the iteration cycles between bounds or crawls (reset steps 1, 7, 35 and free step 18 fail). With the shift
        every constant from 1e-4 to 1e-1 converges at those four steps (1e-3 and 1e-4 in the fewest iterations); 1,
        1e-6, the salt totals and the box widths times a constant do not. (Measured with the amounts in nmol/m^3 as the
        unknowns; the fractions keep 1e-3.)
"""
import json
import sys
from pathlib import Path

DROP_SUB = {"phase_jsolid", "mesa_restart", "phase_update", "water_phase"}
PTC = {"step_limit": 0.0625}   # pseudo-time continuation of the MESA solves
SHARED_ION_SCALE = 1e-3  # per unit ln S: the solid salts' solve scale with the shared-ion residual
DROP_TOP = {"phase_release", "jhyst_store"}


def find(n, key):
    if isinstance(n, dict):
        if n.get("id") == key:
            return n
        for v in n.values():
            r = find(v, key)
            if r is not None:
                return r
    elif isinstance(n, list):
        for v in n:
            r = find(v, key)
            if r is not None:
                return r
    return None


def walk_seqs(n, fn):
    if isinstance(n, dict):
        if "sequence" in n:
            n["sequence"] = fn(n["sequence"])
        for v in n.values():
            walk_seqs(v, fn)
    elif isinstance(n, list):
        for v in n:
            walk_seqs(v, fn)


def solves(n, out):
    if isinstance(n, dict):
        if n.get("solve") == "mesa":
            out.append(n)
        for v in n.values():
            solves(v, out)
    elif isinstance(n, list):
        for v in n:
            solves(v, out)
    return out


args = sys.argv[1:]
src, dst = args[0], args[1]
mesa, resid = None, 1e-10
i = 2
while i < len(args):
    if args[i] == "--mesa":
        mesa = args[i + 1]; i += 2
    elif args[i] == "--mesa-residual":
        resid = float(args[i + 1]); i += 2
    else:
        raise SystemExit(f"unknown argument {args[i]}")
d = json.load(open(src))
sub = find(d["schedule"], "astem_substeps")
if sub is None or "tolerance" not in sub:
    raise SystemExit(f"{src}: no astem_substeps subcycle with a tolerance")
walk_seqs(d["schedule"], lambda s: [x for x in s if x.get("id") not in DROP_SUB | DROP_TOP])
for k in DROP_SUB | DROP_TOP:
    d["operators"].pop(k, None)
# the stored water once, after the last sub-step
nodes = sub["subcycle"]["sequence"]
water = [x for x in nodes if x.get("id") == "water_out"]
if water:
    sub["subcycle"]["sequence"] = [x for x in nodes if x.get("id") != "water_out"]
    top = d["schedule"]["sequence"]
    top.insert(top.index(sub) + 1, water[0])
# MESA's solve no longer starts from a map's restart (mesa_restart dropped): its unknown is not seeded
d["operators"].get("mesa", {}).pop("seeded", None)
if sub.get("after") in DROP_SUB:
    raise SystemExit("subcycle after names a dropped node")
# MESA's shared-ion limits: a tolerance-mode case built with them (set_case_mode.py) mounts MesaIon, whose
# multipliers the MESA solve finds with the solid salts (its residual is part of the mesa operator)
model = Path(src).resolve().parent / d["model"]
mounts = json.load(open(model)).get("models", {}) if model.exists() else {}
shared_ion = "MesaIon" in mounts
fraction = mounts.get("Mesa", {}).get("ref", "").endswith("mosaic_mesa_salt_fraction.esm")
SALTS = "Mesa.x_salt" if fraction else "Mesa.e_salt"
if fraction:
    if mesa != "newton":
        raise SystemExit(f"{src}: a case whose MESA unknown is a fraction needs --mesa newton")
    d["operators"]["solid_salts"] = {"map": {"Mesa.e_salt": "Mesa.e_salt_solved"}}
    walk_seqs(d["schedule"], lambda s: [y for x in s for y in (
        [x, {"id": f"solid_salts_{x['id']}", "map": "solid_salts"}] if x.get("solve") == "mesa" else [x])])
if mesa == "newton":
    if shared_ion:
        d["operators"]["mesa"]["select"] = {"components": ["Mesa", "MesaIon"]}
    for n in solves(d["schedule"], []):
        n["unknowns"] = [SALTS if u == "Mesa.e_salt" else u for u in n["unknowns"]]
        if shared_ion:
            n["unknowns"] = sorted(set(n["unknowns"]) | {"MesaIon.ion_mult"})
        n["method"] = {"newton": {"chord": True}, "linesearch": "backtracking", "linsolve": "block_lu", "step_scope": "block",
                       "scale": {"Mesa.e_salt": "Mesa.salt_scale"}, "converged": {"residual": resid},
                       "maxiter": 200}
        if shared_ion:
            # The shared-ion residual (ln S) with a residual-tied shift of the Newton system (EarthSciIntegrator
            # newton.shift, decision D235) and a constant scale; see the module docstring.
            n["method"]["newton"]["shift"] = 1.0
            n["method"]["scale"] = {SALTS: SHARED_ION_SCALE}
        if n["id"] == "mesa_phase":
            n["method"]["newton"]["chord"] = "subcycle"
            n["method"]["recover"] = [{"method": {"ptc": dict(PTC), "maxiter": 200}}]
        else:
            for k in ("newton", "linesearch"):
                del n["method"][k]
            n["method"]["ptc"] = dict(PTC)
        n["warm_start"] = "previous"
note = (" 2026-12-09 tolerance schedule (tolerance_schedule.py): no per-sub-step phase bookkeeping (phase_jsolid, "
        "mesa_restart, phase_update, water_phase, phase_release, jhyst_store dropped; the model's Aerosol.substep_phase_held = 0)"
        + (f"; MESA solves to residual {resid}, by pseudo-time continuation before the sub-steps and semismooth Newton in them" if mesa == "newton" else "") + ".")
if note not in d.get("description", ""):
    d["description"] = d.get("description", "") + note
json.dump(d, open(dst, "w"), indent=1, ensure_ascii=False)
print("ok", dst, "MESA nodes", [n.get("id") for n in solves(d["schedule"], [])])
