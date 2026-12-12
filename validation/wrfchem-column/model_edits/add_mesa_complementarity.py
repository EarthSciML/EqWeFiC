"""MESA's solid-liquid equilibrium as a complementarity residual for a converged (tolerance-mode) solve
(EqWeFiC branch tolerance-state-phase).

usage: python3 add_mesa_complementarity.py <dir>

<dir> is an EqWeFiC checkout or a case copied from one. Idempotent. Equations only; no solver logic: the residual
is the function a bounded EarthSciIntegrator `solve` (D95) drives to the complementarity conditions
    E_s >= 0,  g_s <= 0,  E_s g_s = 0     (and E_s <= e_salt_max, g_s >= 0 there)
for each of the fifteen soluble salts, where off the switches below g_s = S_s - 1, so S_s <= 1 with S_s = 1
wherever the salt is solid.

Why a second residual. MOSAIC's MESA rate (Eq.flux, GasParticle.mesa_rate) is S - 1 with MOSAIC's own switch-offs
(mesa_flux_salt), built for its relaxation, which only needs a rate. A Newton solve of the complementarity problem
needs a residual that is a function of E everywhere in the box and is not flat:
  (1) S_s is 0 and flat (g = -1, zero derivative) wherever the solid takes more of an ion than the section holds,
      since ions_to_electrolytes clips the liquid at zero; e_salt_max bounds each salt alone, not the salts that
      share an ion, so the box holds such points, and a full Newton step to a salt's bound lands on one. A singular
      Jacobian follows (step 364, levels 13-16, section 1: (NH4)2SO4 and Na2SO4 at their bounds, g = -1, flat).
  (2) Where every liquid electrolyte is gone the liquid holds no water and MOSAIC's rate is 0 for every salt: the
      section is "dry", a point where S is undefined.
  (3) MOSAIC's switch-offs other than Ca(NO3)2 and CaCl2 (a salt under 1% of the liquid electrolytes, or under 1
      mole percent of the totals, with calcium dissolved, does not exchange) make the rate jump with E.
g_cp, the residual paired with E_s:
  - on a salt the section exchanges (the liquid holds water; not Na3H(SO4)2, Ca(NO3)2 or CaCl2, which MOSAIC never
    precipitates):  g_s = S_s - 1 - sum_i nu_si P(q_i),  q_i = liquid_i / total_i the fraction of species i left in
    the liquid (mass balance, before the clip), P(q) = max(0, 1 - q/eps)^2 / eps, eps = cp_liquid_floor (1e-6).
    P is zero while every species keeps at least eps of its total in the liquid, so the solution is MESA's wherever
    that holds; below it P rises to 1/eps at q = 0 and on past it, so g is continuously differentiable, strictly
    decreasing in a salt that takes the last of an ion, and the liquid never empties: a section whose salts are
    supersaturated down to an infinitesimal liquid (MOSAIC's all-solid outcome) ends with eps of each species in
    the liquid, where MOSAIC's 98% all-solid test (Eq.all_solid) classifies it, and never reaches the dry point (2).
    MOSAIC's 1% switch-offs (3) are not applied.
  - otherwise (and on a section MESA does not decide, GasParticle.mesa = 0): g_s = -E_s / cp_scale_s, which makes
    E_s = 0 the unique solution with a regular Jacobian row (MOSAIC starts each such section's MESA from no soluble
    solid and never moves these salts).
A tolerance-mode case couples GasParticle.mesa_rate_cp into Mesa.g instead of GasParticle.mesa_rate
(set_case_mode.py); the WRF-Chem-rule relaxation keeps MOSAIC's rate.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import jsonsurgery as js  # noqa: E402

D = Path(sys.argv[1])


def ix(*a):
    return {"op": "index", "args": list(a)}


def op(o, *a):
    return {"op": o, "args": list(a)}


def ife(c, a, b):
    return op("ifelse", c, a, b)


def faq(out, ranges, expr, reduce=None):
    f = {"op": "faq", "output_idx": out, "args": [], "ranges": {k: {"from": v} for k, v in ranges.items()}, "expr": expr}
    if reduce:
        f["reduce"] = reduce
    return f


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
    return l if isinstance(l, str) else ("D:" + l["args"][0] if l.get("op") == "D" else json.dumps(l, sort_keys=True))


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


KBS = {"k": "lev", "b": "bin", "s": "salt"}
KBI = {"k": "lev", "b": "bin", "i": "sp"}
# species of `sp` per formula unit of salt s (as e_salt_max and a_s count them)
NU = faq([], {"j": "ion"}, op("*", ix("tp.stoich", "s", "j"), ix("mp.ion_species", "j", "i")), reduce="+")

# ------------------------------------------------------------------ the component
p = D / "components/aerosol/mosaic/mesa_salt_equilibrium.esm"
doc, fmt = load(p)
m = next(iter(doc["models"].values()))
set_vars(m, {
    "cp_liquid_floor": {
        "type": "parameter", "units": "1", "default": 1e-6,
        "description": "eps of the complementarity residual g_cp: the fraction of each species' total below which "
                       "the residual's liquid floor P(q) = max(0, 1 - q/eps)^2/eps acts on the salts that hold it."},
}, "activity")
set_vars(m, {
    "q_liquid": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin", "sp"],
        "description": "The fraction of each species left in the liquid by mass balance (a_l_state / a_t, before "
                       "ions_to_electrolytes' clip; negative where the solid takes more than the total), 1 for a "
                       "species the section does not hold."},
    "liquid_floor": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin", "sp"],
        "description": "P(q_liquid) = max(0, 1 - q/eps)^2 / eps, eps = cp_liquid_floor: zero while the liquid keeps "
                       "at least eps of the species, rising to 1/eps at q = 0 and beyond it."},
    "cp_scale": {
        "type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "salt"],
        "description": "The amount scale of g_cp's pinned branch: the salt's total electrolyte amount, floored at 1e-3 "
                       "of the section's largest (as Mesa.salt_scale) and at 1e-30."},
    "g_cp": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin", "salt"],
        "description": "THE COMPLEMENTARITY RESIDUAL paired with the solid E_s for a converged solve (E_s >= 0, "
                       "g_s <= 0, E_s g_s = 0 within 0 <= E_s <= e_salt_max): S_s - 1 - sum_i nu_si liquid_floor_i "
                       "on a salt the section exchanges (its liquid holds water; not Na3H(SO4)2, Ca(NO3)2 or CaCl2), "
                       "else -E_s/cp_scale_s, which pins the salt at no solid. Unlike g and flux it has none of "
                       "MOSAIC's 1% switch-offs (model_off's frac_l and present tests), is never flat where the "
                       "solid overdraws an ion (the liquid floor keeps falling), and keeps eps of every species in "
                       "the liquid, so the liquid never runs dry; S <= 1 holds at every solution where the floor is "
                       "inactive. MOSAIC's own relaxation (the WRF-Chem-rule solve) uses g and flux."},
    "cp_pull": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin", "salt"],
        "description": "-E_s / cp_scale_s: g_cp's pinned branch, for a section MESA does not decide "
                       "(GasParticle.mesa_rate_cp)."},
}, "e_salt_max")
set_eqs(m, [
    {"lhs": "q_liquid", "rhs": faq(["k", "b", "i"], KBI,
                                   ife(op(">", ix("a_t", "k", "b", "i"), 0.0),
                                       op("/", ix("a_l_state", "k", "b", "i"), ix("a_t", "k", "b", "i")), 1.0))},
    {"lhs": "liquid_floor", "rhs": faq(["k", "b", "i"], KBI,
                                       op("/", op("^", op("max", 0.0, op("-", 1.0, op("/", ix("q_liquid", "k", "b", "i"),
                                                                                     "cp_liquid_floor"))), 2),
                                          "cp_liquid_floor"))},
    {"lhs": "cp_scale", "rhs": faq(["k", "b", "s"], KBS,
                                   op("max", ix("elec_t", "k", "b", "s"),
                                      op("max", op("*", 0.001, faq([], {"e": "el"}, ix("elec_t", "k", "b", "e"),
                                                                   reduce="max")), 1e-30)))},
    {"lhs": "cp_pull", "rhs": faq(["k", "b", "s"], KBS,
                                  op("-", op("/", ix("elec_s", "k", "b", "s"), ix("cp_scale", "k", "b", "s"))))},
    {"lhs": "g_cp", "rhs": faq(["k", "b", "s"], KBS,
                               ife(op("and", op(">", ix("wet", "k", "b"), 0.5),
                                      op("and", op("!=", "s", 8), op("and", op("!=", "s", 13), op("!=", "s", 14)))),
                                   op("-", op("-", ix("sat0", "k", "b", "s"), 1.0),
                                      faq([], {"i": "sp"}, op("*", NU, ix("liquid_floor", "k", "b", "i")), reduce="+")),
                                   ix("cp_pull", "k", "b", "s")))},
], "e_salt_max")
save(p, doc, fmt)

# ------------------------------------------------------------------ the column: the residual on the sections MESA decides
# mosaic_column.esm is laid out by hand: edit its text element by element (jsonsurgery), leaving the rest as it is
p = D / "couplings/mosaic_column.esm"
t = p.read_text()
VARS = ["models", "Column", "variables"]
t = js.set_member(t, VARS, "eq_g_cp", {
    "type": "parameter", "units": "1", "shape": ["lev", "bin", "salt"], "default": 0.0,
    "description": "Coupling target: Eq.g_cp, MESA's complementarity residual at MESA's state."}, after="eq_phi")
t = js.set_member(t, VARS, "eq_cp_pull", {
    "type": "parameter", "units": "1", "shape": ["lev", "bin", "salt"], "default": 0.0,
    "description": "Coupling target: Eq.cp_pull, the residual that pins a salt at no solid."}, after="eq_g_cp")
t = js.set_member(t, VARS, "mesa_rate_cp", {
    "type": "unknown", "units": "1", "shape": ["lev", "bin", "salt"],
    "description": "MESA's complementarity residual for a converged solve (Eq.g_cp) on the sections "
                   "aerosol_phase_state hands to MESA (path 6), and -E/scale elsewhere, which pins their unused "
                   "MESA solid at zero so that every section's problem has one solution. A tolerance-mode case "
                   "couples it into Mesa.g; the WRF-Chem-rule relaxation reads mesa_rate."}, after="mesa_rate")
t = js.set_item(t, ["models", "Column", "equations"], lambda e: e.get("lhs") == "mesa_rate_cp",
                {"lhs": "mesa_rate_cp", "rhs": faq(["k", "b", "s"], KBS,
                                                   ife(op(">", ix("mesa", "k", "b"), 0.5), ix("eq_g_cp", "k", "b", "s"),
                                                       ix("eq_cp_pull", "k", "b", "s")))},
                after_match=lambda e: e.get("lhs") == "mesa_rate")
p.write_text(t)

p = D / "couplings/lib/mosaic_gas_particle_processes.esm"
doc, fmt = load(p)
set_coupling(doc, [
    {"type": "variable_map", "from": "Eq.g_cp", "to": "Column.eq_g_cp", "transform": "param_to_var"},
    {"type": "variable_map", "from": "Eq.cp_pull", "to": "Column.eq_cp_pull", "transform": "param_to_var"},
], lambda x: x.get("to") == "Column.eq_phi")
save(p, doc, fmt)
print("ok", D)
