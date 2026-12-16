#!/usr/bin/env python3
"""Tolerance-mode schedule of the MOSAIC column: no WRF-Chem per-sub-step phase bookkeeping (idempotent).

usage: tolerance_schedule.py <in run.json> <out run.json> [--mesa relax|newton] [--mesa-residual R]

On a config whose `astem_substeps` subcycle has a `tolerance` (set_tolerance_mode.py's), for a case whose model
has Aerosol.substep_phase_held = 0 (set_case_mode.py tolerance):
  - drops the maps that hold the ASTEM sub-step's phase from the sub-step's start: phase_jsolid (route and solid
    phase), mesa_restart (the phase update's MESA restart from them), phase_update (the post-sub-step phase
    branch held for the next sub-step) and, at the ASTEM entry, phase_release and jhyst_store, which only serve
    phase_update. The phase is then the state's at every evaluation (Ps.path = aerosol_phase_state's decision).
  - --mesa newton: every MESA solve node is the bounded semismooth Newton of the complementarity problem
    (0 <= e_salt <= e_salt_max, S - 1 <= 0 off the bound, one of them active), per section (block_lu, step_scope
    block), scaled by Mesa.salt_scale, converged to --mesa-residual (default 1e-10), warm start previous,
    with `newton.chord` (EarthSciIntegrator PR #221, decision D220): the Newton iteration keeps its last
    formed Jacobian while each full step at least halves the residual, so every attempt still converges to the
    same residual. On this column the results move by at most 1.7e-6 of WRF-Chem's one-step change and runs are
    3-7% faster; a planner without #221 refuses the key, and the Julia runtime refuses it.
    Each such node falls back on failure to pseudo-transient continuation with a floor on its pseudo-time step
    (EarthSciIntegrator PR #248, decision D234), tried from the starting iterate in turn: floor 1 (1000
    iterations), floor 0.25 (2000 iterations), then Newton under-relaxed by 0.5. The Newton iteration fails in dry upper-level sections that are nearly pure ammonium bisulfate
    (chem-column example, chemistry steps 1 and 7): with the liquid a single salt, its ZSR water shrinks with the
    dissolved salt, so the saturation ratio stays level while the salt precipitates and falls only in the last per
    cent; from no solid the full Newton step leaves the box, every backtracking trial projects onto the bound, where
    the row is held and steps back to zero, and the iteration cycles (or crawls by 2^-7 steps). A plain `ptc`
    fallback stalls on the same plateau, its step shrunk by an earlier transient and never grown back while the
    residual stays level; `dt_min` keeps the flow moving. No one rung converges on every failure seen on the
    column: a floor of 1 overshoots a strongly supersaturated row near the surface (reset step 35: it swings
    between no solid and the bound), a floor of 0.1 stalls on the plateau (steps 1 and 7), and under-relaxation
    crawls at step 7; a floor of 0.25 converges on all four failures seen (reset steps 1, 7 and 35, free step 18).
    Where Newton converges, nothing changes (the fallback runs only after a failed attempt), and each rung converges
    to the same residual 1e-10 (step 35's results from the three rungs that converge agree to 1.3e-9).
"""
import json
import sys

DROP_SUB = {"phase_jsolid", "mesa_restart", "phase_update"}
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
# MESA's solve no longer starts from a map's restart (mesa_restart dropped): its unknown is not seeded
d["operators"].get("mesa", {}).pop("seeded", None)
if sub.get("after") in DROP_SUB:
    raise SystemExit("subcycle after names a dropped node")
if mesa == "newton":
    for n in solves(d["schedule"], []):
        n["method"] = {"newton": {"chord": True}, "linesearch": "backtracking", "linsolve": "block_lu", "step_scope": "block",
                       "scale": {"Mesa.e_salt": "Mesa.salt_scale"}, "converged": {"residual": resid},
                       "maxiter": 200,
                       "recover": [{"method": {"ptc": {"dt0": 1.0, "dt_min": 1.0}, "maxiter": 1000}},
                                   {"method": {"ptc": {"dt0": 0.25, "dt_min": 0.25}, "maxiter": 2000}},
                                   {"underrelax": 0.5}]}
        n["warm_start"] = "previous"
note = (" 2026-12-09 tolerance schedule (tolerance_schedule.py): no per-sub-step phase bookkeeping (phase_jsolid, "
        "mesa_restart, phase_update, phase_release, jhyst_store dropped; the model's Aerosol.substep_phase_held = 0)"
        + (f"; MESA solves by semismooth Newton to residual {resid}, newton.chord (EarthSciIntegrator D220), falling back to "
           "ptc with dt_min 1 then 0.25 (D234), then under-relaxed Newton" if mesa == "newton" else "") + ".")
if note not in d.get("description", ""):
    d["description"] = d.get("description", "") + note
json.dump(d, open(dst, "w"), indent=1, ensure_ascii=False)
print("ok", dst, "MESA nodes", [n.get("id") for n in solves(d["schedule"], [])])
