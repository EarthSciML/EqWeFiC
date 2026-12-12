"""WRF-Chem's fixed Kelvin procedure as a map, and the aerosol water as WRF-Chem stores it (EqWeFiC branch
kelvin-onepass-water-diag, stacked on substep-form-electrolytes).

usage: python3 add_kelvin_pass_water_diag.py <dir>

<dir> is an EqWeFiC checkout or a case copied from one (it must hold components/aerosol/mosaic/ and
couplings/eqatmchem_scm_aerosol.esm). Idempotent: every edit sets a variable, an equation or a coupling
edge to its final value, so running it twice changes nothing. Equations and model structure only, no tests.

What it edits:
  components/aerosol/mosaic/mosaic_phase_parameters.esm  kelvin_toler, kelvin_toler_humid, kelvin_rh_humid
                                                          (aerosol_phase_state's two Kelvin tolerances)
  components/aerosol/mosaic/aerosol_phase_state.esm      kelvin_toler, kelvin_rel_err, aw_pass, aw_start:
                                                          one pass of aerosol_phase_state's Kelvin loop as a
                                                          map source, and the water activity it starts from
  couplings/eqatmchem_scm_aerosol.esm                     Aerosol.water_zsr
                                                          (<- Zsr.water), Aerosol.phase_wet (<- Ps.wet),
                                                          Aerosol.water_rsub_zsr (the water WRF-Chem stores)
The run-config nodes are add_kelvin_pass_nodes.py's: with EarthSciIntegrator D200 a WRF-Chem-rule config maps
Kelvin.aw itself (the kelvin operator lists it in "mapped"), so no second model file and no Aerosol.aw_kel
(2026-12-08; earlier versions added Aerosol.aw_kel, which this version removes).
"""
import json
import sys
from pathlib import Path

D = Path(sys.argv[1])
MOSAIC = D / "components/aerosol/mosaic"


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
    return json.loads(s), (ind, s.endswith("\n"))


def save(p, d, fmt):
    ind, nl = fmt
    p.write_text(json.dumps(d, indent=ind, ensure_ascii=False) + ("\n" if nl else ""))


def set_vars(m, new, after):
    """Insert (or replace) the variables of `new` right after variable `after`, in order."""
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
    """Insert (or replace) equations, keyed by their lhs, right after the equation whose lhs key is `after`."""
    keys = {lhs_key(e) for e in new}
    eqs = [e for e in m["equations"] if lhs_key(e) not in keys]
    i = next((j for j, e in enumerate(eqs) if lhs_key(e) == after), len(eqs) - 1)
    m["equations"] = eqs[:i + 1] + list(new) + eqs[i + 1:]


def set_coupling(doc, new, after_pred):
    """Insert (or replace) variable_map edges, keyed by (from, to), after the first edge after_pred matches."""
    keys = {(c["from"], c["to"]) for c in new}
    cs = [c for c in doc["coupling"] if (c.get("from"), c.get("to")) not in keys]
    i = next((j for j, c in enumerate(cs) if after_pred(c)), len(cs) - 1)
    doc["coupling"] = cs[:i + 1] + list(new) + cs[i + 1:]


# ------------------------------------------------------------------ phase parameters
p = MOSAIC / "mosaic_phase_parameters.esm"
doc, fmt = load(p)
m = next(iter(doc["models"].values()))
set_vars(m, {
    "kelvin_toler": {
        "type": "parameter", "units": "1", "default": 0.009999999776482582,
        "description": "aerosol_phase_state's kelvin_toler = 1.e-2 (binary32, held in real(kind=8)) where rh_pc <= 99: "
                       "the relative change of the water activity at or below which its Kelvin loop stops."},
    "kelvin_toler_humid": {
        "type": "parameter", "units": "1", "default": 9.999999974752427e-07,
        "description": "aerosol_phase_state's kelvin_toler = 1.e-6 (binary32) where rh_pc > 99."},
    "kelvin_rh_humid": {
        "type": "parameter", "units": "percent", "default": 99.0,
        "description": "The relative humidity (percent) above which aerosol_phase_state's Kelvin loop uses the tighter "
                       "tolerance: if (rh_pc .le. 99) kelvin_toler = 1.e-2, else 1.e-6."},
}, "pc_to_frac")
save(p, doc, fmt)

# ------------------------------------------------------------------ aerosol_phase_state
p = MOSAIC / "aerosol_phase_state.esm"
doc, fmt = load(p)
m = next(iter(doc["models"].values()))
set_vars(m, {
    "kelvin_toler": {
        "type": "unknown", "units": "1", "shape": ["lev"],
        "description": "The Kelvin loop's stopping tolerance kelvin_toler: pp.kelvin_toler (1e-2) where rh_pc <= 99, "
                       "pp.kelvin_toler_humid (1e-6) above."},
    "kelvin_rel_err": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"],
        "description": "The Kelvin loop's rel_err = |(ah2o_a_new - ah2o_a)/ah2o_a| at this water activity, ah2o_a_new = aw_next."},
    "aw_pass": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"],
        "description": "ONE PASS of aerosol_phase_state's Kelvin loop (WRF v4.8.0 module_mosaic_therm.F, label 10), from "
                       "the water activity ah2o_a: where the bin holds liquid (wet; an all-solid bin leaves the loop "
                       "before calculate_kelvin) and rel_err > kelvin_toler, the loop moves to aw_next = aw0/K(ah2o_a); "
                       "otherwise it stops and keeps ah2o_a (the update its tolerance declined to apply is NOT taken). "
                       "WRF-Chem's fixed procedure, not a solver: a map's source (a WRF-Chem comparison's run config "
                       "writes it into the water activity it evaluates the phase state at, after a map from aw_start; "
                       "the Fortran's cap of ten updates is ten such maps). A pass at a water activity where the loop "
                       "has stopped returns it unchanged, so passes after the stop change nothing. On path 6 the "
                       "Fortran re-runs MESA inside each pass; here the pass reads the phase state at the MESA "
                       "solution the consumer holds, as the Kelvin solve's residual (kelvin_residual) does. The "
                       "Kelvin root itself (kelvin_residual = 0) is the converged alternative, solved by a run config."},
    "aw_start": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"],
        "description": "The water activity aerosol_phase_state starts each call's Kelvin loop from, ah2o_a(ibin) = "
                       "ah2o = rh_pc*0.01 (aw0) for every bin: a map's source, applied before the aw_pass maps."},
}, "kelvin_residual")
set_eqs(m, [
    {"lhs": "kelvin_toler", "rhs": ife(op("<=", "rh_pc", "pp.kelvin_rh_humid"), "pp.kelvin_toler", "pp.kelvin_toler_humid")},
    {"lhs": "kelvin_rel_err", "rhs": op("abs", op("/", op("-", "aw_next", "ah2o_a"), "ah2o_a"))},
    {"lhs": "aw_pass", "rhs": faq(["k", "b"], {"k": "lev", "b": "bin"},
                                  ife(op("and", op(">", ix("wet", "k", "b"), 0.5),
                                         op(">", ix("kelvin_rel_err", "k", "b"), ix("kelvin_toler", "k"))),
                                      ix("aw_next", "k", "b"), ix("ah2o_a", "k", "b")))},
    {"lhs": "aw_start", "rhs": faq(["k", "b"], {"k": "lev", "b": "bin"}, ix("aw0", "k"))},
], "kelvin_residual")
save(p, doc, fmt)

# ------------------------------------------------------------------ coupled model
p = D / "couplings/eqatmchem_scm_aerosol.esm"
doc, fmt = load(p)
a = doc["models"]["Aerosol"]
set_vars(a, {
    "water_zsr": {
        "type": "parameter", "units": "kg/m^3", "shape": ["lev", "bin"], "default": 0.0,
        "description": "Coupling target: Zsr.water, the ZSR water of the liquid electrolytes ions_to_electrolytes forms "
                       "(compute_activities' aerosol_water(jliquid)) at the bin water activity."},
    "phase_wet": {
        "type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 1.0,
        "description": "Coupling target: Ps.wet, 1 where the bin holds liquid (not all solid)."},
    "water_rsub_zsr": {
        "type": "unknown", "units": "mol/mol", "shape": ["lev", "bin"],
        "description": "The aerosol water as WRF-Chem stores it after ASTEM (map_mosaic_species, imap = 1, water_a conv2b): "
                       "water_a is last set by compute_activities, the ZSR water of the liquid electrolytes (water_zsr), "
                       "in a bin that holds liquid; an all-solid bin holds none (adjust_solid_aerosol sets water_a = 0, "
                       "and compute_activities is not called). A diagnostic, a map's source: a WRF-Chem-rule run "
                       "config writes it at each ASTEM sub-step's start (after the tiny-absorption seed), so the value "
                       "kept is the last sub-step's start, as WRF-Chem's; a tolerance run config at the step's end. "
                       "Ungated, water_zsr counts water in sections the phase state calls all solid (2.2e-11 kg/m3 in "
                       "sections 7-8 of levels 25-49 at step 409 of the multi-step case, where WRF-Chem holds none)."},
}, "water_rsub")
set_eqs(a, [
    {"lhs": "water_rsub_zsr", "rhs": faq(["k", "b"], {"k": "lev", "b": "bin"},
                                         op("/", ife(op(">", ix("phase_wet", "k", "b"), 0.5), ix("water_zsr", "k", "b"), 0.0),
                                            ix("conv2a", "k")))},
], "water_rsub")
# D200: the run config maps Kelvin.aw directly ("mapped": ["Kelvin.aw"]); no Aerosol.aw_kel state.
a["variables"].pop("aw_kel", None)
a["equations"] = [e for e in a["equations"] if not (isinstance(e.get("lhs"), dict) and e["lhs"].get("args") == ["aw_kel"])]
set_coupling(doc, [
    {"type": "variable_map", "from": "Zsr.water", "to": "Aerosol.water_zsr", "transform": "param_to_var",
     "description": "the ZSR water of the liquid electrolytes, for the stored-water diagnostic"},
    {"type": "variable_map", "from": "Ps.wet", "to": "Aerosol.phase_wet", "transform": "param_to_var",
     "description": "whether the bin holds liquid, for the stored-water diagnostic"},
], lambda c: c.get("from") == "Ps.water" and c.get("to") == "Aerosol.water_a")
save(p, doc, fmt)
print("ok", D)
