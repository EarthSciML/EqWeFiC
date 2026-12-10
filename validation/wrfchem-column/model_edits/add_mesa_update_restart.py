"""WRF-Chem's restart of the post-sub-step MESA phase update (EqWeFiC branch mesa-update-restart, stacked on
round3-integration = #69 + #64 + #67).

usage: python3 add_mesa_update_restart.py <dir>

<dir> is an EqWeFiC checkout or a case copied from one (it must hold couplings/eqatmchem_scm_aerosol.esm and
couplings/mosaic_mesa_equilibrium.esm). Idempotent. Equations and model structure only; the run-config nodes
are add_mesa_update_nodes.py's.

WRF-Chem (module_mosaic_therm.F, ASTEM_semi_volatiles 6015-6025 and ASTEM_update_phase_eqblm 6276-6354) updates
each section's phase after every ASTEM sub-step. On the lower hysteresis leg, once the section is found not to
be all solid by composition (no salt above ptol_mol_astem) or by the mutual deliquescence humidity, it runs
MESA_PTC from the solids the section holds, except that a section the sub-step integrated as all solid
(jphase = jsolid) is first fully deliquesced (do_full_deliquescence: every soluble salt into the liquid, CaSO4
and CaCO3 kept solid) and MESA_PTC starts from no soluble solid.

What it edits:
  couplings/mosaic_mesa_equilibrium.esm  Mesa.deliquesce (parameter), Mesa.e_salt_update (observed): the solid
                                         salts the update starts MESA from, a map's source for Mesa.e_salt
  couplings/eqatmchem_scm_aerosol.esm    Aerosol.phase_solid_sub (held state, no tendency): 1 where the current
                                         sub-step integrates the section as all solid, written by a map at the
                                         sub-step's start; coupled into Mesa.deliquesce where a
                                         run mounts Mesa (make_aerosol_case.py), and read by Aerosol.fe_jp
                                         (form_electrolytes after the sub-step by the same jphase)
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


# ------------------------------------------------------------------ MESA pass
p = D / "couplings/mosaic_mesa_equilibrium.esm"
doc, fmt = load(p)
m = doc["models"]["Mesa"]
set_vars(m, {
    "deliquesce": {
        "type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
        "description": "1 where ASTEM's phase update after a sub-step fully deliquesces the section before MESA_PTC: "
                       "the sub-step integrated it as all solid (jphase = jsolid; ASTEM_update_phase_eqblm, "
                       "module_mosaic_therm.F 6343-6349). 0 (the default) elsewhere."},
}, "e_salt_max")
set_vars(m, {
    "e_salt_update": {
        "type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "salt"],
        "description": "The solid salts ASTEM's phase update after a sub-step starts MESA_PTC from "
                       "(ASTEM_update_phase_eqblm, module_mosaic_therm.F 6343-6349): none where deliquesce is 1 "
                       "(do_full_deliquescence dissolves every soluble salt; CaSO4 and CaCO3 stay solid, as "
                       "elec_s_fixed keeps them), else the solids the section holds, e_salt. WRF-Chem's fixed "
                       "procedure, not a solver: a map's source, which a WRF-Chem-rule run config writes into "
                       "e_salt right before the post-sub-step MESA solve, so that solve starts from it "
                       "(EarthSciIntegrator D207). aerosol_phase_state's own MESA call (ASTEM entry, after the "
                       "non-volatile stage) always deliquesces first: all zero, the solve's initial value."},
}, "deliquesce")
set_eqs(m, [
    {"lhs": "e_salt_update", "rhs": faq(["k", "b", "s"], {"k": "lev", "b": "bin", "s": "salt"},
                                        ife(op(">", ix("deliquesce", "k", "b"), 0.5), 0.0,
                                            ix("e_salt", "k", "b", "s")))},
], "elec_s")
save(p, doc, fmt)

# ------------------------------------------------------------------ coupled model
p = D / "couplings/eqatmchem_scm_aerosol.esm"
doc, fmt = load(p)
a = doc["models"]["Aerosol"]
set_vars(a, {
    "phase_solid_sub": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
        "description": "HELD (no tendency): 1 where the current ASTEM sub-step integrates the section as all solid "
                       "(jphase = jsolid, from jaerosolstate = all_solid at the sub-step's start: ASTEM_flux's solid "
                       "route, Rates.route_solid), 0 elsewhere. WRF-Chem keeps jphase from the sub-step's fluxes to "
                       "its phase update, which fully deliquesces such a section before MESA_PTC; the phase state "
                       "here is a function of the current composition, which the sub-step has moved by then (a "
                       "section can cross X_T = 2 or its deliquescence humidity during the sub-step), so a "
                       "WRF-Chem-rule run config writes it by a map at the sub-step's start and the phase update "
                       "reads it (Mesa.deliquesce, coupled where a run mounts MESA's unknown, as make_aerosol_case.py "
                       "does). ASTEM_flux_mix's jsolid for mixed sections with solid NaCl or "
                       "CaCl2 under HNO3, or with both solid NH4NO3 and NH4Cl (its cases 3 and 4), is not "
                       "included."},
}, "phase_state")
set_eqs(a, [
    {"lhs": {"op": "D", "args": ["phase_solid_sub"], "wrt": "t"}, "rhs": 0.0},
], "fe_jp")
# form_electrolytes after the sub-step by the same held jphase (ASTEM_semi_volatiles 6003-6013)
FE_DESC_END = ("Ps.state is read at the state the map sees, with the sub-step's MESA solution and water activity.")
fe = a["variables"]["fe_jp"]
fe["description"] = fe["description"].split(" Ps.state is read at")[0].split(" The sub-step's jphase is read")[0] + (
    " The sub-step's jphase is read from Aerosol.phase_solid_sub, which a run config writes at the sub-step's start "
    "(2026-12-08): Ps.state read at the map's own state, after the sub-step has moved the composition, called a "
    "section all solid that WRF-Chem integrated as mixed (it crossed X_T = 2 or its deliquescence humidity during "
    "the sub-step) and degassed its ammonium and nitrate (step 364, sections 5:7, 9:6, 10:6: X_T 2.0000 where "
    "WRF-Chem ends at 2.0037-2.0158). A run config that applies form_elec must also write phase_solid_sub.")
for e in a["equations"]:
    if e["lhs"] == "fe_jp":
        e["rhs"] = ife(op(">", "phase_solid_sub", 0.5), 1.0, 3.0)
# the form_electrolytes test state holds the held phase WRF's entry gives (all solid where jaerosolstate = 1)
for t in a.get("tests", []):
    if t["id"] == "eqatmchem_scm_aerosol_step364_form_electrolytes":
        nl = len(t["initial_conditions"]["Aerosol.r"]); nb = len(t["initial_conditions"]["Aerosol.r"][0])
        ps = [[0.0] * nb for _ in range(nl)]
        for x in t["assertions"]:
            if x["variable"] == "FormElec.form_jp" and x["expected"] == 1.0:
                ps[x["coords"]["lev"] - 1][x["coords"]["bin"] - 1] = 1.0
        t["initial_conditions"]["Aerosol.phase_solid_sub"] = ps
        if "Aerosol.phase_solid_sub" not in t["description"]:
            t["description"] += (" Aerosol.phase_solid_sub, the held sub-step phase form_jp reads, is set to 1 on the "
                                 "all-solid sections (jaerosolstate 1) and 0 elsewhere.")
# The coupling into Mesa.deliquesce goes with the other couplings into Mesa, where a run mounts MESA's unknown
# (a case built by make_aerosol_case.py); the repository's document does not mount Mesa.
DELIQ = {"type": "variable_map", "from": "Aerosol.phase_solid_sub", "to": "Mesa.deliquesce", "transform": "param_to_var",
         "description": "the sections the current ASTEM sub-step integrated as all solid, which the phase update "
                        "deliquesces before MESA (Mesa.e_salt_update)"}
if "Mesa" in doc["models"]:
    set_coupling(doc, [DELIQ], lambda c: c.get("to") == "Mesa.e_salt_max")
else:
    doc["coupling"] = [c for c in doc["coupling"] if c.get("to") != "Mesa.deliquesce"]
save(p, doc, fmt)
print("ok", D)
