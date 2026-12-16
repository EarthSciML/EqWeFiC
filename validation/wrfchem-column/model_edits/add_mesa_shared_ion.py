"""MESA's tolerance-mode equilibrium with shared-ion limits: complementarity of each solid salt with its saturation
(in chemical-potential form) and of each liquid species with a multiplier (EqWeFiC branch tolerance-mesa-shared-ion).

usage: python3 add_mesa_shared_ion.py <dir>

<dir> is an EqWeFiC checkout (after add_mesa_complementarity.py). Idempotent. Equations only: no solver logic. A
tolerance-mode case mounts what this writes (case/set_case_mode.py tolerance); the WRF-Chem-rule case does not, and
none of it is read there.

THE PROBLEM. MESA's equilibrium is the minimum of the section's Gibbs energy over the solid salts E_j, subject to
mass balance (the liquid holds n_i = a_t_i - sum_j nu_ji E_j of each liquid species i: SO4, NO3, Cl, NH4, MSA, Na,
Ca, nu_ji the species per formula unit of salt j, as e_salt_max counts them) and nonnegativity, E_j >= 0 and
n_i >= 0. With the Lagrangian L = G - sum_j sigma_j E_j - sum_i lambda_i n_i, multipliers sigma_j, lambda_i >= 0,
stationarity in E_j reads
    mu_j(solid) - sum_i nu_ji mu_i(liquid) - sigma_j + sum_i nu_ji lambda_i = 0,
and mu_j(solid) - sum_i nu_ji mu_i = -RT ln S_j (S_j = activity_j / K_j, MOSAIC's saturation ratio). Writing the
multipliers in units of RT and eliminating sigma_j = sum_i nu_ji lambda_i - ln S_j >= 0, the KKT conditions are
    0 <= E_j        complementary to   g_j = ln S_j - sum_i nu_ji lambda_i <= 0        (each salt j)
    0 <= lambda_i   complementary to   n_i >= 0                                        (each species i)
A salt is either absent (E_j = 0, S_j <= 1 when no species it holds is used up), or at saturation (S_j = 1), or
held by a used-up species (n_i = 0, lambda_i > 0): then S_j may exceed 1, by exp(sum_i nu_ji lambda_i), the same
excess for every salt that shares the species. MOSAIC's activities are not derived from a Gibbs function, but the
equilibrium they define is this one: the same conditions with MOSAIC's S_j.

Where the conditions are decided. Off the limits (every n_i > 0) lambda = 0 and the conditions are MESA's own,
E_j >= 0, S_j <= 1, E_j (S_j - 1) = 0. In MOSAIC's activity model S_j falls to zero as a species it holds runs out
while other liquid remains (S_j ~ n_i^nu_ji), so such a limit is never reached: the root sits just inside it. A
limit is reached only when the section's liquid runs out as a whole (all-solid, MOSAIC's efflorescence), where S
of the remaining liquid stays finite (MOSAIC's molalities are amounts over the ZSR water, homogeneous of degree 0
in the liquid amounts): there the multipliers carry the excess saturation. The salts' own upper bounds e_salt_max
(one salt taking all of a species) stay in the model; the shared limits are the multiplier conditions.

THE RESIDUALS.
  Eq.g_cp (salt j, paired with Mesa.e_salt_j, which a solve keeps in [0, e_salt_max]):
      ln max(S_j^f, sat_floor) + sum_i nu_ji (shortfall_i - ion_mult_i)
    on a salt the section exchanges (its liquid holds water; not Na3H(SO4)2, Ca(NO3)2 or CaCl2), else -E_j/cp_scale_j.
    S_j^f is S_j from activities evaluated at the liquid floored at delta_i = cp_liquid_floor * a_t_i (a_l_floor,
    through a second ions_to_electrolytes -> ZSR water -> MTEM activities chain that a tolerance case mounts and
    nothing else reads), so the activities are only ever evaluated at a positive liquid; the liquid the section
    hands on (I2E.a, Mesa.a_liq) is untouched, so the floor passes no mass on. shortfall_i =
    min(0, n_i - delta_i) / delta_i continues ln S_j linearly below the floor with the slope of ln n_i^nu_ji at
    delta_i, the value S_j takes when species i is trace in the liquid (MOSAIC's activity is a product of ion
    molalities to their stoichiometric powers): continuous, strictly decreasing in a salt that takes the last of a
    species and never flat, past the floor and past the limit n_i = 0 (where an iterate may go: the limit is not a
    box bound). Above the floor it is zero, so wherever every species keeps more than delta_i of its total in the
    liquid the solution is the exact one. ln S rather than S - 1: the conditions are the same off the limits, and
    on them the multipliers enter additively in chemical potential, as stationarity gives them; and ln S of a salt
    precipitating from a near single-salt liquid (S level until the last per cent, then falling to zero) is concave
    in E_j, on which Newton's iteration converges monotonically once past the root. sat_floor (1e-100) only keeps
    the logarithm finite where MOSAIC switches an activity off (act_on: bisulfate salts of a sulfate-poor liquid):
    there g is about -230 and the salt goes to its lower bound.
  MesaIon.0 ~ -(q_liquid_i + ion_reg * ion_mult_i) (species i, paired with MesaIon.ion_mult_i >= 0;
    couplings/mosaic_mesa_shared_ion.esm): q_liquid_i = n_i / a_t_i (1 for a species the section does not hold).
    ion_reg (1e-12) is a proximal regularization: it gives the multiplier row a diagonal, which keeps the
    Newton matrix regular where a solid takes two species' last amounts at once (exact stoichiometry: the
    multipliers are then not unique, only their sum per salt is) and lets the planner pair the row with its
    multiplier (EarthSciIntegrator spec/plan.md section 5.9). At a used-up species the liquid is
    -ion_reg * ion_mult_i * a_t_i, within 1e-11 of zero for a multiplier of order 10 (the solve's tolerance is
    1e-10); ions_to_electrolytes clips it, so the liquid handed on holds none of it.
The tolerance-mode liquid-floor penalty (Eq.liquid_floor: 0 -> 1/eps across the last eps of a species, 1e9-1e16
beyond) is removed: it made the shared limit a wall a few per mil from the root of every all-ammonium section.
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
    return l if isinstance(l, str) else json.dumps(l, sort_keys=True)


def set_eqs(m, new, after):
    keys = {lhs_key(e) for e in new}
    eqs = [e for e in m["equations"] if lhs_key(e) not in keys]
    i = next((j for j, e in enumerate(eqs) if lhs_key(e) == after), len(eqs) - 1)
    m["equations"] = eqs[:i + 1] + list(new) + eqs[i + 1:]


KBS = {"k": "lev", "b": "bin", "s": "salt"}
KBI = {"k": "lev", "b": "bin", "i": "sp"}
NU = faq([], {"j": "ion"}, op("*", ix("tp.stoich", "s", "j"), ix("mp.ion_species", "j", "i")), reduce="+")
DELTA = op("*", "cp_liquid_floor", ix("a_t", "k", "b", "i"))
SPECIES = ["so4", "no3", "cl", "nh4", "msa", "na", "ca"]

# ------------------------------------------------------------------ the component
p = D / "components/aerosol/mosaic/mesa_salt_equilibrium.esm"
doc, fmt = load(p)
m = next(iter(doc["models"].values()))
if "g_cp" not in m["variables"]:
    raise SystemExit(f"{p}: no g_cp (run add_mesa_complementarity.py first)")
for v in ("liquid_floor", "ln_sat_floor", "cp_sat_floor"):
    m["variables"].pop(v, None)
m["equations"] = [e for e in m["equations"] if lhs_key(e) not in ("liquid_floor", "ln_sat_floor")]
set_vars(m, {
    "cp_liquid_floor": {
        "type": "parameter", "units": "1", "default": 1e-6,
        "description": "delta of the complementarity residual g_cp, as a fraction of each species' total: the "
                       "activities g_cp reads are evaluated at the liquid floored at delta (a_l_floor), and below "
                       "it ln S is continued linearly (liquid_shortfall)."},
    "activity_floor": {
        "type": "parameter", "units": "1", "shape": ["lev", "bin", "el"], "default": 0.0,
        "description": "Coupling target (tolerance mode): the electrolyte activities at the floored liquid a_l_floor "
                       "(a second ions_to_electrolytes -> ZSR water -> MTEM activities chain, "
                       "couplings/lib/mosaic_mesa_shared_ion.esm). Read only by g_cp."},
    "molal": {
        "type": "parameter", "units": "mol/kg", "default": 1.0,
        "description": "One mol/kg: the unit molality MOSAIC's dimensionless equilibrium constants keq_sl are in."},
    "gam_floor": {
        "type": "parameter", "units": "1", "shape": ["lev", "bin", "el"], "default": 1.0,
        "description": "Coupling target (tolerance mode): the MTEM mean activity coefficients at the floored liquid "
                       "a_l_floor (the activity is the product of the ion molalities to their stoichiometric powers "
                       "times gam to their sum). Read only by g_cp, through n_sat_floor."},
    "water_floor": {
        "type": "parameter", "units": "kg/m^3", "shape": ["lev", "bin"], "default": 0.0,
        "description": "Coupling target (tolerance mode): the ZSR water of the floored liquid a_l_floor. Read only "
                       "by g_cp, whose salts exchange where it is positive."},
    "ion_mult": {
        "type": "parameter", "units": "1", "shape": ["lev", "bin", "sp"], "default": 0.0,
        "description": "Coupling target (tolerance mode): the multiplier lambda_i of the limit n_i >= 0 on each "
                       "liquid species, in units of RT (MesaIon.ion_mult, couplings/mosaic_mesa_shared_ion.esm). "
                       "Read only by g_cp."},
}, "activity")
set_vars(m, {
    "q_liquid": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin", "sp"],
        "description": "The fraction of each species left in the liquid by mass balance (a_l_state / a_t, before "
                       "ions_to_electrolytes' clip; negative where the solids take more than the total), 1 for a "
                       "species the section does not hold. Its sign is the shared-ion limit of the tolerance-mode "
                       "solve (MesaIon)."},
    "a_l_floor": {
        "type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "sp"],
        "description": "The liquid by mass balance floored at cp_liquid_floor of each species' total: the liquid at "
                       "which g_cp's activities are evaluated (tolerance mode). Not the liquid the section holds or "
                       "hands on (a_l_state, I2E.a)."},
    "liquid_shortfall": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin", "sp"],
        "description": "min(0, a_l_state - delta) / delta, delta = cp_liquid_floor * a_t: how far below the floor the "
                       "liquid of each species is, in units of the floor (0 above it and for a species the section "
                       "does not hold). nu times it continues ln S linearly below the floor with the slope of "
                       "ln n^nu at the floor."},
    "cp_scale": {
        "type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "salt"],
        "description": "The amount scale of g_cp's pinned branch: the salt's total electrolyte amount, floored at 1e-3 "
                       "of the section's largest (as Mesa.salt_scale) and at 1e-30."},
    "nu_act": {
        "type": "unknown", "units": "1", "shape": ["salt"],
        "description": "The number of ions per formula unit of each salt (the power of gam in its activity)."},
    "sat_root": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin", "salt"],
        "description": "S^(1/nu_act) at the floored liquid: activity_floor / keq_sl (0 for Na3H(SO4)2, as sat0; "
                       "floored at 1e-300, which keeps the root's derivative finite where an activity is off) to the "
                       "power 1/nu_act, the ratio of the salt's mean ionic molality to its saturated value."},
    "n_sat_floor": {
        "type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "salt"],
        "description": "The amount of the salt the floored liquid's water holds at saturation: water_floor K^(1/nu) / "
                       "(mol_per_nmol gam c^(1/nu)), c the product of the stoichiometric coefficients to their own "
                       "powers, so that n_sat_floor * sat_root is the salt's dissolved amount as its activity counts "
                       "it (exactly that for a liquid of the one salt)."},
    "shortfall_factor": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin", "salt"],
        "description": "1 + sum_i (nu_si / sum_i nu_si) liquid_shortfall_i: the first-order continuation of the "
                       "salt's mean molality below the floor (1 above it, 0 where every species the salt holds is "
                       "used up, negative past that)."},
    "g_cp": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin", "salt"],
        "description": "THE COMPLEMENTARITY RESIDUAL paired with the solid E_s for a converged solve (E_s >= 0, "
                       "g_s <= 0, E_s g_s = 0 within 0 <= E_s <= e_salt_max), the stationarity condition of the "
                       "section's Gibbs energy in chemical-potential form: ln S_s + sum_i nu_si (liquid_shortfall_i - "
                       "ion_mult_i) on a salt the section exchanges (its floored liquid holds water; not "
                       "Na3H(SO4)2, Ca(NO3)2 or CaCl2), else -E_s/cp_scale_s, which pins the salt at no solid. "
                       "ion_mult_i, the multiplier of the shared limit n_i >= 0 (MesaIon), is zero unless the solids "
                       "take all of species i; then the salts that hold it may stay supersaturated, all by the same "
                       "exp(nu lambda). S is evaluated at the floored liquid, continued below the floor; MOSAIC's "
                       "1% switch-offs (model_off's frac_l and present tests) are not applied. MOSAIC's own "
                       "relaxation (the WRF-Chem-rule solve) uses g and flux. Derivation: "
                       "validation/wrfchem-column/model_edits/add_mesa_shared_ion.py."},
    "cp_pull": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin", "salt"],
        "description": "-E_s / cp_scale_s: g_cp's pinned branch, for a section MESA does not decide "
                       "(GasParticle.mesa_rate_cp)."},
}, "e_salt_max")
SAT_F = op("/", ife(op("==", "s", 8), 0.0, ix("activity_floor", "k", "b", "s")), ix("keq_sl", "k", "s"))
CSTOICH = faq([], {"j": "ion"}, op("^", ix("tp.stoich", "s", "j"), ix("tp.stoich", "s", "j")), reduce="*")
set_eqs(m, [
    {"lhs": "q_liquid", "rhs": faq(["k", "b", "i"], KBI,
                                   ife(op(">", ix("a_t", "k", "b", "i"), 0.0),
                                       op("/", ix("a_l_state", "k", "b", "i"), ix("a_t", "k", "b", "i")), 1.0))},
    {"lhs": "a_l_floor", "rhs": faq(["k", "b", "i"], KBI, op("max", ix("a_l_state", "k", "b", "i"), DELTA))},
    {"lhs": "liquid_shortfall", "rhs": faq(["k", "b", "i"], KBI,
                                           ife(op(">", ix("a_t", "k", "b", "i"), 0.0),
                                               op("/", op("min", 0.0, op("-", ix("a_l_state", "k", "b", "i"), DELTA)),
                                                  DELTA), 0.0))},
    {"lhs": "cp_scale", "rhs": faq(["k", "b", "s"], KBS,
                                   op("max", ix("elec_t", "k", "b", "s"),
                                      op("max", op("*", 0.001, faq([], {"e": "el"}, ix("elec_t", "k", "b", "e"),
                                                                   reduce="max")), 1e-30)))},
    {"lhs": "cp_pull", "rhs": faq(["k", "b", "s"], KBS,
                                  op("-", op("/", ix("elec_s", "k", "b", "s"), ix("cp_scale", "k", "b", "s"))))},
    {"lhs": "nu_act", "rhs": faq(["s"], {"s": "salt"}, faq([], {"j": "ion"}, ix("tp.stoich", "s", "j"), reduce="+"))},
    {"lhs": "sat_root", "rhs": faq(["k", "b", "s"], KBS, op("^", op("max", SAT_F, 1e-300), op("/", 1.0, ix("nu_act", "s"))))},
    {"lhs": "n_sat_floor", "rhs": faq(["k", "b", "s"], KBS,
                                      op("/", op("*", op("*", ix("water_floor", "k", "b"), "molal"),
                                                 op("^", ix("keq_sl", "k", "s"), op("/", 1.0, ix("nu_act", "s")))),
                                         op("*", op("*", "tp.mol_per_nmol", op("max", ix("gam_floor", "k", "b", "s"), 1e-300)),
                                            op("^", CSTOICH, op("/", 1.0, ix("nu_act", "s"))))))},
    {"lhs": "shortfall_factor", "rhs": faq(["k", "b", "s"], KBS,
                                           op("+", 1.0, op("/", faq([], {"i": "sp"}, op("*", NU, ix("liquid_shortfall", "k", "b", "i")), reduce="+"),
                                                           op("max", faq([], {"i": "sp"}, NU, reduce="+"), 1))))},
    {"lhs": "g_cp", "rhs": faq(["k", "b", "s"], KBS,
                               ife(op("and", op(">", ix("water_floor", "k", "b"), 0.0),
                                      op("and", op("!=", "s", 8), op("and", op("!=", "s", 13), op("!=", "s", 14)))),
                                   op("*", op("/", ix("n_sat_floor", "k", "b", "s"), ix("cp_scale", "k", "b", "s")),
                                      op("-", op("*", ix("sat_root", "k", "b", "s"), ix("shortfall_factor", "k", "b", "s")),
                                         op("exp", op("/", faq([], {"i": "sp"}, op("*", NU, ix("ion_mult", "k", "b", "i")), reduce="+"),
                                                      ix("nu_act", "s"))))),
                                   ix("cp_pull", "k", "b", "s")))},
], "e_salt_max")
save(p, doc, fmt)

# ------------------------------------------------------------------ the multipliers and the floored chain's glue
LEV_BIN = ["lev", "bin"]
ion = {
    "esm": "2.1.0",
    "metadata": {
        "name": "MosaicMesaSharedIon",
        "authors": ["EqWeFiC"],
        "description": (
            "The shared-ion limits of MOSAIC's MESA equilibrium in its converged (tolerance-mode) form: for each liquid "
            "species i (SO4, NO3, Cl, NH4, MSA, Na, Ca) of each section, the liquid left by mass balance n_i stays "
            "nonnegative, in complementarity with a multiplier lambda_i >= 0 (MesaIon.ion_mult), which enters each "
            "salt's residual mesa_salt_equilibrium.esm g_cp = ln S_j + sum_i nu_ji (shortfall_i - lambda_i). "
            "Together they are the Karush-Kuhn-Tucker conditions of the section's Gibbs energy minimum subject to "
            "mass balance and E_j >= 0, n_i >= 0 (derivation: validation/wrfchem-column/model_edits/"
            "add_mesa_shared_ion.py). An EarthSciIntegrator bounded `solve` node pairs the residual 0 ~ "
            "-(q_liquid + ion_reg ion_mult) with ion_mult >= 0 (the bound is declared here, as `lb`) and solves it "
            "with Mesa.e_salt. The model also splits the floored liquid (ions_to_electrolytes at Eq.a_l_floor) into "
            "the species compute_activities reads. A tolerance-mode case mounts it with "
            "couplings/lib/mosaic_mesa_shared_ion.esm (validation/wrfchem-column/case/set_case_mode.py); the "
            "WRF-Chem-rule case does not.")},
    "metaparameters": {
        "NLEV": {"type": "integer", "default": 1, "description": "Grid cells (model levels); 1 for a single cell."},
        "NBIN": {"type": "integer", "default": 1, "description": "MOSAIC size sections per cell; 1 for a single bin."}},
    "index_sets": {"lev": {"kind": "interval", "size": "NLEV"}, "bin": {"kind": "interval", "size": "NBIN"},
                   "sp": {"kind": "interval", "size": 7}},
    "models": {"MesaIon": {
        "variables": {
            "q_liquid": {
                "type": "parameter", "units": "1", "shape": ["lev", "bin", "sp"], "default": 1.0,
                "description": "The fraction of each species left in the liquid by mass balance (coupled from "
                               "Eq.q_liquid): negative where the solids take more than the section holds."},
            "ion_reg": {
                "type": "parameter", "units": "1", "default": 1e-12,
                "description": "Proximal regularization of the limit: at a used-up species the liquid is "
                               "-ion_reg * ion_mult of its total, not zero. It keeps the multipliers' rows regular "
                               "where one salt takes two species' last amounts at once (exact stoichiometry), where "
                               "the multipliers are otherwise not unique."},
            "ion_mult": {
                "type": "unknown", "units": "1", "shape": ["lev", "bin", "sp"], "default": 0.0, "lb": 0,
                "description": "THE MULTIPLIERS: lambda_i, in units of RT, of the limit n_i >= 0 on each liquid "
                               "species. Algebraic: `0 ~ -(q_liquid + ion_reg ion_mult)` constrains it, with the "
                               "bound ion_mult >= 0 declared here: zero while the liquid keeps some of the species, "
                               "positive only where the solids take all of it, where it is the excess chemical "
                               "potential the solids that hold the species may keep (S_j = exp(sum_i nu_ji lambda_i))."
                               " Starting value 0."},
            "a_floor": {
                "type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "sp"], "default": 0.0,
                "description": "ions_to_electrolytes' liquid at the floored liquid Eq.a_l_floor (coupled from the "
                               "floored chain's ions_to_electrolytes)."},
            **{s: {"type": "unknown", "units": "nmol/m^3", "shape": LEV_BIN,
                   "description": f"Floored liquid {s} handed to the floored chain's compute_activities."}
               for s in SPECIES},
        },
        "equations": [
            {"lhs": 0.0, "rhs": faq(["k", "b", "i"], {"k": "lev", "b": "bin", "i": "sp"},
                                    op("-", op("+", ix("q_liquid", "k", "b", "i"),
                                               op("*", "ion_reg", ix("ion_mult", "k", "b", "i")))))},
            *[{"lhs": s, "rhs": faq(["k", "b"], {"k": "lev", "b": "bin"}, ix("a_floor", "k", "b", n + 1))}
              for n, s in enumerate(SPECIES)],
        ]}},
}
(D / "couplings/mosaic_mesa_shared_ion.esm").write_text(json.dumps(ion, indent=1) + "\n")

# ------------------------------------------------------------------ the coupling library
roles = {
    "Column": "The MOSAIC column model (couplings/mosaic_column.esm Column; GasParticle in a joint column).",
    "Lg": "mtem_binary_log_gamma.esm, as the column mounts it.",
    "Const": "mosaic_gas_equilibrium_constants.esm, as the column mounts it.",
    "Eq": "mesa_salt_equilibrium.esm, as the column mounts it.",
    "Ion": "couplings/mosaic_mesa_shared_ion.esm MesaIon.",
    "I2EFloor": "A second ions_to_electrolytes.esm: the liquid electrolytes of the floored liquid.",
    "ZsrFloor": "A second aerosol_water_zsr.esm: their ZSR water.",
    "ActFloor": "A second mtem_activities.esm: their activities.",
}


def vm(f, t, desc):
    return {"type": "variable_map", "from": f, "to": t, "transform": "param_to_var", "description": desc}


lib = {
    "esm": "1.1.0",
    "metadata": {
        "name": "MosaicMesaSharedIon",
        "description": (
            "Coupling library (esm-spec 10.9): the edges of MESA's converged (tolerance-mode) equilibrium with "
            "shared-ion limits (couplings/mosaic_mesa_shared_ion.esm) in a MOSAIC column. The activities of the "
            "complementarity residual Eq.g_cp are evaluated at the liquid floored at a fraction of each species' total "
            "(Eq.a_l_floor) by a second ions_to_electrolytes -> ZSR water -> MTEM activities chain, so that they are "
            "only evaluated at a positive liquid, while the column's own chain (I2E, Zsr, Act) keeps the liquid the "
            "section holds and hands on; and the multipliers of the shared limits (Ion.ion_mult) enter g_cp. Imported "
            "by a tolerance-mode case (validation/wrfchem-column/case/set_case_mode.py), which mounts the roles "
            "I2EFloor, ZsrFloor, ActFloor and Ion."),
        "tags": ["coupling-library", "wrf-chem", "chem_opt-170", "tolerance"]},
    "coupling_roles": {k: {"description": v} for k, v in roles.items()},
    "coupling": [
        vm("Eq.a_l_floor", "I2EFloor.a_in", "the floored liquid into ions_to_electrolytes"),
        vm("I2EFloor.elec", "ZsrFloor.elec", "its liquid electrolytes into the ZSR water"),
        vm("Column.ah2o_a", "ZsrFloor.a_w", "the bin's water activity, as the column's own ZSR water reads it"),
        vm("Column.aer_c", "ZsrFloor.aer_t", "the totals, for the kappa water of the non-electrolytes"),
        vm("ZsrFloor.water", "ActFloor.water", "the water the activities are molalities in"),
        vm("I2EFloor.elec", "ActFloor.elec", "the liquid electrolytes weight the MTEM mixing rule"),
        vm("I2EFloor.a", "Ion.a_floor", "ions_to_electrolytes' floored liquid, split by species"),
        *[vm(f"Ion.{s}", f"ActFloor.{s}", f"floored liquid {s} into compute_activities") for s in SPECIES],
        vm("Lg.log_gamz", "ActFloor.log_gamz", "binary activity coefficients"),
        vm("Const.keq_hso4", "ActFloor.keq_hso4", "bisulfate dissociation constant"),
        vm("Const.k_w", "ActFloor.k_w", "water's ion product"),
        vm("ActFloor.activity", "Eq.activity_floor", "the activities at the floored liquid, for g_cp"),
        vm("ActFloor.gam", "Eq.gam_floor", "the mean activity coefficients at the floored liquid, for g_cp's n_sat"),
        vm("ZsrFloor.water", "Eq.water_floor", "the water of the floored liquid, for g_cp's exchange test"),
        vm("Eq.q_liquid", "Ion.q_liquid", "the fraction of each species left in the liquid: the shared limits"),
        vm("Ion.ion_mult", "Eq.ion_mult", "the multipliers of the shared limits, into g_cp"),
    ],
}
(D / "couplings/lib/mosaic_mesa_shared_ion.esm").write_text(json.dumps(lib, indent=2) + "\n")
print("ok", D)
