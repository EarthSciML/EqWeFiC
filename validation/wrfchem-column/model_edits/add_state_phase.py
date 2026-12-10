"""The ASTEM sub-step's phase as a function of the state unless a WRF-Chem-rule run holds it (EqWeFiC branch
tolerance-state-phase, stacked on mixed-solid-reform = #74).

usage: python3 add_state_phase.py <dir>

<dir> is an EqWeFiC checkout or a case copied from one (it must hold couplings/eqatmchem_scm_aerosol.esm).
Idempotent. Equations and model structure only; which maps a run applies is the run config's.

#72 and #74 hold three things over an ASTEM sub-step, written by the map phase_jsolid at the sub-step's start, as
WRF-Chem keeps them from the sub-step's start to its phase update: the all-solid route (Aerosol.phase_solid_sub,
form_electrolytes' jphase and the phase update's full deliquescence), the mixed route (Aerosol.phase_mix_sub,
form_electrolytes on each phase) and the solid phase (Aerosol.r_solid, reset to the solid at the state and advanced
by the solid fluxes). With them held, the maps after a sub-step depend on where the sub-step started, so the
result of a sub-step sequence depends on the sub-step lengths; a step-doubling subcycle cannot converge on it.

Aerosol.substep_phase_held (parameter, default 0) says which a run uses:
  1  WRF-Chem-rule: the held values, as #72/#74 read them (the run config writes them with phase_jsolid);
  0  each is decided by the current state: the all-solid and mixed routes ASTEM takes at the state
     (Rates.route_solid, Rates.route_mix, coupled into Aerosol.phase_route_solid and phase_route_mix) and the
     solid phase at the state (r_solid_start); r_solid's tendency dr_solid is zero.
The readers go through Aerosol.phase_solid_jp, phase_mix_jp and r_solid_jp. A case builder sets the parameter per
mode (set_case_mode.py); the inline tests that set the held values set it to 1.
"""
import json
import sys
from pathlib import Path

D = Path(sys.argv[1])


def ix(*a):
    return {"op": "index", "args": list(a)}


def op(o, *a):
    return {"op": o, "args": list(a)}


def ife(c, a, b):
    return op("ifelse", c, a, b)


def faq(out, ranges, expr):
    return {"op": "faq", "output_idx": out, "args": [],
            "ranges": {k: {"from": v} for k, v in ranges.items()}, "expr": expr}


def load(p):
    s = p.read_text()
    ind = 1 if s.startswith("{\n \"") else 2
    return json.loads(s), (ind, s.endswith("\n"), s.isascii())


def save(p, d, fmt):
    ind, nl, ascii_only = fmt
    p.write_text(json.dumps(d, indent=ind, ensure_ascii=ascii_only) + ("\n" if nl else ""))


def set_vars(m, new, after):
    v = {k: x for k, x in m["variables"].items() if k not in new}
    out = {}
    for k, x in v.items():
        out[k] = x
        if k == after:
            out.update(new)
    if after not in v:
        out.update(new)
    m["variables"] = out


def lhs_key(e):
    l = e["lhs"]
    if isinstance(l, str):
        return l
    if isinstance(l, dict) and l.get("op") == "D":
        return "D:" + l["args"][0]
    return json.dumps(l, sort_keys=True)


def set_eqs(m, new, after):
    keys = {lhs_key(e) for e in new}
    eqs = [e for e in m["equations"] if lhs_key(e) not in keys]
    i = next((j for j, e in enumerate(eqs) if lhs_key(e) == after), len(eqs) - 1)
    m["equations"] = eqs[:i + 1] + list(new) + eqs[i + 1:]


def set_coupling(doc, new, after_pred):
    keys = {(c["from"], c["to"]) for c in new}
    cs = [c for c in doc["coupling"] if (c.get("from"), c.get("to")) not in keys]
    i = next((j for j, c in enumerate(cs) if after_pred(c)), len(cs) - 1)
    doc["coupling"] = cs[:i + 1] + list(new) + cs[i + 1:]


def rename(e, old, new):
    """Replace every bare-name reference `old` by `new` in an expression."""
    if isinstance(e, str):
        return new if e == old else e
    if isinstance(e, list):
        return [rename(x, old, new) for x in e]
    if isinstance(e, dict):
        return {k: (v if k in ("op", "output_idx", "ranges", "reduce") else rename(v, old, new)) for k, v in e.items()}
    return e


HELD = op(">", "substep_phase_held", 0.5)
p = D / "couplings/eqatmchem_scm_aerosol.esm"
doc, fmt = load(p)
a = doc["models"]["Aerosol"]
held_default = a["variables"].get("substep_phase_held", {}).get("default", 0.0)  # a case's mode, if already set
set_vars(a, {
    "substep_phase_held": {
        "type": "parameter", "units": "1", "default": held_default,
        "description": "Which phase the maps after an ASTEM sub-step read. 1 (WRF-Chem-rule): the phase held over the "
                       "sub-step, as WRF-Chem keeps jphase and the solid phase from the sub-step's start to its phase "
                       "update: phase_solid_sub, phase_mix_sub and r_solid, which the run config writes by a map at "
                       "each sub-step's start. 0 (the default): the phase at the current state, phase_route_solid, "
                       "phase_route_mix and r_solid_start, so that every map and rate is a function of the state, "
                       "which an adaptive integration of the sub-steps needs (with held values, a sub-step's result "
                       "depends on where the sub-step started). A case builder sets it per mode."},
    "phase_route_solid": {
        "type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
        "description": "1 where ASTEM takes the all-solid route at the state (coupled from Rates.route_solid)."},
    "phase_route_mix": {
        "type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
        "description": "1 where ASTEM takes the mixed route at the state (coupled from Rates.route_mix)."},
}, "phase_mix_sub")
set_vars(a, {
    "phase_solid_jp": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"],
        "description": "1 where the sub-step's phase is all solid, as the maps after a sub-step read it: "
                       "phase_solid_sub where substep_phase_held is 1, else phase_route_solid (the state's)."},
    "phase_mix_jp": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"],
        "description": "1 where the sub-step's route is mixed, as the maps after a sub-step read it: phase_mix_sub "
                       "where substep_phase_held is 1, else phase_route_mix (the state's)."},
    "r_solid_jp": {
        "type": "unknown", "units": "mol/mol", "shape": ["lev", "bin", "comp"],
        "description": "The solid phase form_electrolytes(jsolid) re-forms on a mixed-route section: r_solid (held "
                       "and advanced over the sub-step) where substep_phase_held is 1, else r_solid_start (the "
                       "state's)."},
}, "r_solid_start")
LB = {"k": "lev", "b": "bin"}
set_eqs(a, [
    {"lhs": "phase_solid_jp", "rhs": faq(["k", "b"], LB, ife(HELD, ix("phase_solid_sub", "k", "b"),
                                                            ix("phase_route_solid", "k", "b")))},
    {"lhs": "phase_mix_jp", "rhs": faq(["k", "b"], LB, ife(HELD, ix("phase_mix_sub", "k", "b"),
                                                          ix("phase_route_mix", "k", "b")))},
    {"lhs": "r_solid_jp", "rhs": faq(["k", "b", "c"], {"k": "lev", "b": "bin", "c": "comp"},
                                     ife(HELD, ix("r_solid", "k", "b", "c"), ix("r_solid_start", "k", "b", "c")))},
], "r_solid_start")
for e in a["equations"]:
    k = lhs_key(e)
    if k == "fe_jp":
        e["rhs"] = rename(e["rhs"], "phase_solid_sub", "phase_solid_jp")
    elif k in ("fe_a_in", "fe_g_in", "fe_hcl_before", "fe_gas_in"):
        e["rhs"] = rename(e["rhs"], "phase_mix_sub", "phase_mix_jp")
    elif k == "fes_a_in":
        e["rhs"] = rename(e["rhs"], "r_solid", "r_solid_jp")
    elif k == "D:r_solid":
        e["rhs"] = "dr_solid"
    elif k == "dr_solid":
        # gated inside the observed: D(r_solid) stays a bare reference, so the planner attributes the term to Rates
        x = e["rhs"]["expr"]
        if not (x.get("op") == "ifelse" and x["args"][0] == HELD):
            e["rhs"]["expr"] = ife(HELD, x, 0.0)
left = [lhs_key(e) for e in a["equations"] if lhs_key(e) not in ("phase_solid_jp", "phase_mix_jp", "r_solid_jp")
        and any(n in json.dumps(e["rhs"]) for n in ('"phase_solid_sub"', '"phase_mix_sub"'))]
assert not left, left

v = a["variables"]
v["phase_solid_sub"]["description"] = v["phase_solid_sub"]["description"].split(" Read through phase_solid_jp")[0] + (
    " Read through phase_solid_jp, only where substep_phase_held is 1.")
v["phase_mix_sub"]["description"] = v["phase_mix_sub"]["description"].split(" Read through phase_mix_jp")[0] + (
    " Read through phase_mix_jp, only where substep_phase_held is 1.")
v["r_solid"]["description"] = v["r_solid"]["description"].split(" Read through r_solid_jp")[0] + (
    " Read through r_solid_jp, only where substep_phase_held is 1; with 0 it has no tendency.")
fe = v["fe_jp"]
fe["description"] = fe["description"].split(" Which phase it reads is")[0] + (
    " Which phase it reads is phase_solid_jp's: the held sub-step phase (substep_phase_held = 1, WRF-Chem-rule) or "
    "the state's.")

# the tests that set the held values are WRF-Chem-rule states
for t in a.get("tests", []):
    ic = t.get("initial_conditions", {})
    if any(k in ic for k in ("Aerosol.phase_solid_sub", "Aerosol.phase_mix_sub", "Aerosol.r_solid")):
        t.setdefault("parameter_overrides", {})["Aerosol.substep_phase_held"] = 1.0
        if "substep_phase_held" not in t["description"]:
            t["description"] += " Aerosol.substep_phase_held is 1: the held values are read."

NEW = [
    {"type": "variable_map", "from": "Rates.route_solid", "to": "Aerosol.phase_route_solid", "transform": "param_to_var",
     "description": "the all-solid route at the state, the sub-step's phase where it is not held"},
    {"type": "variable_map", "from": "Rates.route_mix", "to": "Aerosol.phase_route_mix", "transform": "param_to_var",
     "description": "the mixed route at the state, the sub-step's route where it is not held"},
]
set_coupling(doc, NEW, lambda c: c.get("to") == "Aerosol.flux_s_sub")
# A case that mounts MESA's unknown couples the held phase into it (make_aerosol_case.py): read it as the maps do.
for c in doc["coupling"]:
    if c.get("to") == "Mesa.deliquesce" and c.get("from") == "Aerosol.phase_solid_sub":
        c["from"] = "Aerosol.phase_solid_jp"
    if c.get("to") == "Mesa.reform" and c.get("from") == "Aerosol.phase_mix_sub":
        c["from"] = "Aerosol.phase_mix_jp"
save(p, doc, fmt)
print("ok", D)
