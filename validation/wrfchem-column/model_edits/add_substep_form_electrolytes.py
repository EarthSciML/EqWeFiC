"""MOSAIC's per-sub-step form_electrolytes and the solid-evaporation cap of ASTEM (EqWeFiC branch
substep-form-electrolytes, stacked on section-moving-step).

usage: python3 add_substep_form_electrolytes.py <dir>

<dir> is an EqWeFiC checkout or a case copied from one (it must hold components/aerosol/mosaic/,
couplings/lib/ and couplings/eqatmchem_scm_aerosol.esm). Idempotent: every edit sets a variable,
an equation or a coupling edge to its final value, so running it twice changes nothing.

What it edits (equations and model structure only, no tests):
  components/aerosol/mosaic/conform_electrolytes.esm   parameter form_jp: conform_electrolytes (0, default),
                                                        form_electrolytes(jsolid / jliquid / jtotal) (1 / 2 / 3)
  components/aerosol/mosaic/astem_solid_surface_equilibrium.esm   df_hno3, df_hcl, df_nh3, dry_case3a
  components/aerosol/mosaic/astem_rate_assembly.esm   the solid-evaporation cap (dt_sub, vol_s, alpha_s,
                                                        evap_max_s, flux_s_capped; daer uses the capped flux)
  couplings/lib/mosaic_gas_particle_processes.esm,
  couplings/mosaic_astem_rates.esm (if present)        Sol -> Rates edges of the cap's inputs
  couplings/eqatmchem_scm_aerosol.esm                  second mount FormElec and the map sources
                                                        Aerosol.r_formed, hno3_formed, hcl_formed, nh3_formed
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


def faq(out, ranges, expr, reduce=None):
    d = {"op": "faq", "output_idx": out, "args": [], "ranges": {k: ({"from": v} if isinstance(v, str) else v) for k, v in ranges.items()}, "expr": expr}
    if reduce:
        d["reduce"] = reduce
    return d


def load(p):
    s = p.read_text()
    return json.loads(s), s.endswith("\n")


def save(p, d, nl):
    p.write_text(json.dumps(d, indent=2, ensure_ascii=False) + ("\n" if nl else ""))


def set_vars(m, new, after):
    """Insert (or replace) the variables of `new` right after variable `after`, in order."""
    v = {k: x for k, x in m["variables"].items() if k not in new}
    out = {}
    for k, x in v.items():
        out[k] = x
        if k == after:
            out.update(new)
    assert after in v
    m["variables"] = out


def set_eqs(m, new, after):
    """Set the equations whose lhs are in `new` (a list of equations); new ones go after lhs `after`."""
    lhs = {e["lhs"] for e in new if isinstance(e["lhs"], str)}
    old = {e["lhs"]: e for e in m["equations"] if isinstance(e["lhs"], str) and e["lhs"] in lhs}
    out = []
    for e in m["equations"]:
        if isinstance(e["lhs"], str) and e["lhs"] in lhs:
            continue
        out.append(e)
        if e["lhs"] == after:
            out += new
    assert any(e is new[0] for e in out), after
    m["equations"] = out


def replace_eq(m, e):
    for i, x in enumerate(m["equations"]):
        if x["lhs"] == e["lhs"]:
            m["equations"][i] = e
            return
    raise KeyError(e["lhs"])


def set_edges(d, edges, after_pred):
    """Insert coupling edges (deduplicated on from/to) after the last edge matching after_pred."""
    key = lambda c: (c.get("from"), c.get("to"))
    keys = {key(c) for c in edges}
    cs = [c for c in d["coupling"] if key(c) not in keys]
    pos = max(i for i, c in enumerate(cs) if after_pred(c)) + 1
    d["coupling"] = cs[:pos] + edges + cs[pos:]


# ---------------------------------------------------------------- conform_electrolytes.esm
p = MOSAIC / "conform_electrolytes.esm"
d, nl = load(p)
m = d["models"]["MosaicConformElectrolytes"]
V = m["variables"]
FORM_JP = (
    "Which of MOSAIC's two electrolyte-forming routines the call is, and for which phase (WRF v4.8.0 module_mosaic_therm.F): "
    "0 (the default) conform_electrolytes, which mosaic_dynamic_solver and ASTEM_non_volatiles call on the totals; "
    "1, 2, 3 form_electrolytes(jp) for jp = jsolid, jliquid, jtotal, which ASTEM_semi_volatiles calls on every bin after each "
    "sub-step. The routines share everything but the end: conform_electrolytes and form_electrolytes(jsolid) degas the nitrate "
    "and chloride no salt took (degas_hno3, degas_hcl), form_electrolytes(jliquid) and (jtotal) keep them in the particle as "
    "dissolved HNO3 and HCl (form_hno3, form_hcl); all four degas the ammonium no salt took (degas_nh3). form_caco3 acts for "
    "jtotal and jsolid only, so with form_jp = 2 the calcium left after CaCl2 forms no CaCO3 and electrolytes_to_ions drops it. "
    "0 and 1 are the same computation. A [lev, bin] array so that a consumer can pick the phase per section.")
set_vars(m, {"form_jp": {"type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0, "description": FORM_JP}}, "g_in")
set_vars(m, {
    "keep_acids": {"type": "unknown", "units": "1", "shape": ["lev", "bin"],
                   "description": "1 where the call keeps the leftover nitrate and chloride as dissolved acids (form_hno3, form_hcl: form_jp 2 or 3), 0 where it degasses them (form_jp 0 or 1)."},
    "hno3_kept": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin"],
                  "description": "Electrolyte HNO3 (form_hno3, keep_acids = 1): the NO3 no salt took, every nitrate in the sulfate-rich domain; 0 when it is degassed."},
    "hcl_kept": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin"],
                 "description": "Electrolyte HCl (form_hcl, keep_acids = 1): the Cl no salt took, every chloride in the sulfate-rich domain; 0 when it is degassed."},
}, "elec")
V = m["variables"]
V["elec"]["description"] = ("The bin's electrolytes electrolyte(:, jp) as the routine leaves them. HHSO4 and Na3H(SO4)2 are always zero (never formed here); "
                            "HNO3 and HCl are hno3_kept and hcl_kept, zero unless form_jp is 2 or 3 (the acids are degassed otherwise).")
V["dg_hno3"]["description"] = "Nitrate degassed to HNO3 (degas_hno3): the NO3 no salt took; 0 where the call keeps it as HNO3 (keep_acids)."
V["dg_hcl"]["description"] = "Chloride degassed to HCl (degas_hcl): the Cl no salt took (zero after a chloride deficit); 0 where the call keeps it as HCl (keep_acids)."
V["no3_p3"]["description"] = "NO3 left after NH4NO3: degassed as HNO3, or kept as HNO3 (keep_acids)."
V["cl_p3"]["description"] = "Cl left after NH4Cl: degassed as HCl, or kept as HCl (keep_acids)."
V["caco3_p"]["description"] = ("CaCO3 = every remaining Ca (form_caco3, which acts for jp = jtotal and jsolid: conform_electrolytes and form_jp 1, 3); "
                               "0 for form_electrolytes(jliquid) (form_jp 2), whose remaining Ca electrolytes_to_ions drops. Carbonate is set to it.")
V["co3"]["description"] = "Carbonate aer(ico3_a, jp) = CaCO3 (zero in the sulfate-rich domain, where electrolytes_to_ions sets it from a CaCO3 of zero, and for form_jp 2)."
poor = op(">", "poor", 0.5)
replace_eq(m, {"lhs": "caco3_p", "rhs": ife(op("and", op(">", "form_jp", 1.5), op("<", "form_jp", 2.5)), 0.0, "ca_p4")})
replace_eq(m, {"lhs": "dg_hno3", "rhs": ife(op(">", "keep_acids", 0.5), 0.0, ife(poor, "no3_p3", "no3_0"))})
replace_eq(m, {"lhs": "dg_hcl", "rhs": ife(op(">", "keep_acids", 0.5), 0.0, ife(poor, "cl_p3", "cl_0"))})
set_eqs(m, [
    {"lhs": "keep_acids", "rhs": ife(op(">", "form_jp", 1.5), 1.0, 0.0)},
    {"lhs": "hno3_kept", "rhs": ife(op(">", "keep_acids", 0.5), ife(poor, "no3_p3", "no3_0"), 0.0)},
    {"lhs": "hcl_kept", "rhs": ife(op(">", "keep_acids", 0.5), ife(poor, "cl_p3", "cl_0"), 0.0)},
], "elec_r")
el_old = next(e for e in m["equations"] if e["lhs"] == "elec")
inner = el_old["rhs"]["expr"]
if inner["op"] == "ifelse" and inner["args"][0] == op("==", "e", 18.0):      # already edited: take the original branch
    inner = inner["args"][2]["args"][2]
replace_eq(m, {"lhs": "elec", "rhs": faq(["k", "b", "e"], {"k": "lev", "b": "bin", "e": "el"},
    ife(op("==", "e", 18.0), ix("hno3_kept", "k", "b"), ife(op("==", "e", 19.0), ix("hcl_kept", "k", "b"), inner)))})
desc = d["metadata"]["description"]
PHASE = ("\n\nFORM_ELECTROLYTES (form_jp, 2026-12-07). SUBROUTINE form_electrolytes(jp) is conform_electrolytes with one difference at the end: "
         "for jp = jsolid it degasses the leftover nitrate and chloride as conform_electrolytes does, for jp = jliquid or jtotal it keeps them "
         "as dissolved HNO3 and HCl (form_hno3, form_hcl); ammonium left over is degassed in every case (degas_nh3), and form_caco3 forms no "
         "CaCO3 for jliquid. The parameter form_jp picks the routine per section (0 conform_electrolytes, the default, so every existing "
         "consumer is unchanged; 1, 2, 3 form_electrolytes for jsolid, jliquid, jtotal). ASTEM_semi_volatiles calls form_electrolytes on "
         "every bin after each sub-step, by jphase: jsolid for an all-solid bin, jliquid for a liquid one, both on their own phases for a "
         "jtotal one, then form_electrolytes(jtotal) on their sum (couplings/eqatmchem_scm_aerosol.esm applies that as the map FormElec).")
desc = desc.replace(PHASE, "")
i = desc.index("\n\nGASES ACROSS BINS")
d["metadata"]["description"] = desc[:i] + PHASE + desc[i:]
save(p, d, nl)

# ---------------------------------------------------------------- astem_solid_surface_equilibrium.esm
p = MOSAIC / "astem_solid_surface_equilibrium.esm"
d, nl = load(p)
m = next(iter(d["models"].values()))
set_vars(m, {
    "dry_case3a": {"type": "unknown", "units": "1",
                   "description": "idry_case3a: 1 where ASTEM_flux_dry_case3a ran (case 3 with gas HNO3 above 1e-5 nmol/m3: HNO3 displaces HCl from NaCl/CaCl2). ASTEM_calculate_dtmax then takes the bin's whole solid chloride aer(icl_a, jsolid) as what HCl evaporates from, and lets all of it go in one sub-step (alpha = 1)."},
    "df_hno3": {"type": "unknown", "units": "nmol/m^3",
                "description": "The solid surface's HNO3 driving force df_gas_s(ihno3_g), gas less surface value: gas HNO3 in the acid sinks (cases 1, 3a), g - Keq0/s_NH3 over solid NH4NO3 (case 4a), the flux over kg where case 4ab scales the acid fluxes; cond_hno3/kg_hno3 in every case. 0 where kg is 0."},
    "df_hcl": {"type": "unknown", "units": "nmol/m^3",
               "description": "The solid surface's HCl driving force df_gas_s(ihcl_g): cond_hcl/kg_hcl, except in case 3 where HCl leaves the particle (cond_hcl <= 0 after 3a or 3b ran), where ASTEM_flux_dry_case3a/3b set it to minus the solid chloride, -aer(icl_a, jsolid). 0 where kg is 0."},
    "df_nh3": {"type": "unknown", "units": "nmol/m^3",
               "description": "The solid surface's NH3 driving force df_gas_s(inh3_g): cond_nh3/kg_nh3, except in case 4 with both salts active and enough NH3 (ASTEM_flux_dry_case4ab without scaling), which keeps case 4b's g_NH3 - s_NH3 over NH4Cl although the NH3 flux is the sum of both salts'. 0 where kg is 0."},
}, "cond_nh3")
g3 = op(">", "case3", 0.0)
set_eqs(m, [
    {"lhs": "dry_case3a", "rhs": ife(op("and", g3, op(">", "gas_hno3", "ap.gas_min")), 1.0, 0.0)},
    {"lhs": "df_hno3", "rhs": ife(op(">", "kg_hno3", 0.0), op("/", "cond_hno3", "kg_hno3"), 0.0)},
    {"lhs": "df_hcl", "rhs": ife(op("and", g3, op("and", op("<=", "cond_hcl", 0.0),
                                                   op("or", op(">", "acid_hno3", 0.0), op("and", op(">", "prod_nh4cl", 0.0), op(">", "on_nh4cl", 0.0))))),
                                 op("neg", "cl_s"), ife(op(">", "kg_hcl", 0.0), op("/", "cond_hcl", "kg_hcl"), 0.0))},
    {"lhs": "df_nh3", "rhs": ife(op("and", op(">", "case4", 0.0), op("and", op(">", "on_nh4no3", 0.0), op("and", op(">", "on_nh4cl", 0.0), op("<=", "nh3_need", "nh3_max")))),
                                 op("-", "gas_nh3", "s4b_nh3"), ife(op(">", "kg_nh3", 0.0), op("/", "cond_nh3", "kg_nh3"), 0.0))},
], "cond_nh3")
desc = d["metadata"]["description"]
DF = ("\n\nDRIVING FORCES (2026-12-07). df_hno3, df_hcl and df_nh3 are ASTEM's df_gas_s and dry_case3a its idry_case3a, which "
      "ASTEM_calculate_dtmax reads to cap how much of a solid bin can evaporate in one sub-step (astem_rate_assembly.esm, alpha_s).")
desc = desc.replace(DF, "")
i = desc.index("\n\nReference:")
d["metadata"]["description"] = desc[:i] + DF + desc[i:]
save(p, d, nl)

# ---------------------------------------------------------------- astem_rate_assembly.esm
p = MOSAIC / "astem_rate_assembly.esm"
d, nl = load(p)
m = next(iter(d["models"].values()))
set_vars(m, {
    "df_s_hno3": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin"], "default": 0.0,
                  "description": "Coupling target: the solid surface's HNO3 driving force df_gas_s (astem_solid_surface_equilibrium.esm df_hno3, lifted over lev x bin)."},
    "df_s_hcl": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin"], "default": 0.0,
                 "description": "Coupling target: the solid surface's HCl driving force df_gas_s (astem_solid_surface_equilibrium.esm df_hcl)."},
    "df_s_nh3": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin"], "default": 0.0,
                 "description": "Coupling target: the solid surface's NH3 driving force df_gas_s (astem_solid_surface_equilibrium.esm df_nh3)."},
    "dry_case3a": {"type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
                   "description": "Coupling target: idry_case3a (astem_solid_surface_equilibrium.esm dry_case3a), 1 where HNO3 displaces HCl from the solid."},
    "dt_sub": {"type": "parameter", "units": "s", "default": 0.0,
               "description": ("The length of the ASTEM sub-step the rates are applied over (WRF's dtmax), which the solid-evaporation cap "
                               "(flux_s_capped) needs. A run binds it to its ASTEM node's interval (EarthSciIntegrator run-config bind_dt, \"node\"). "
                               "0 (the default) is the rate at an infinitesimal step, where the cap never acts.")},
}, "rtol_eqb")
set_vars(m, {
    "df_s": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "gas"],
             "description": "ASTEM's solid-surface driving force df_gas_s(iv, ibin) on an all-solid bin (route_solid), on the gas axis (0 for H2SO4 and MSA, and on the other routes)."},
    "vol_s": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "gas"],
              "description": ("ASTEM_calculate_dtmax's volatile_s: what a solid bin can lose of the ion each gas forms: HNO3 the solid NH4NO3; "
                              "HCl the solid NH4Cl, or all of the solid chloride where HNO3 displaces it (dry_case3a); NH3 the solid NH4NO3 plus NH4Cl; 0 for H2SO4 and MSA.")},
    "n_evap_s": {"type": "unknown", "units": "1", "shape": ["lev", "gas"],
                 "description": "sum_bin_s: the number of the cell's bins whose solid evaporates the gas (flux_s < 0)."},
    "avg_df_s": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "gas"],
                 "description": "avg_df_gas_s: the evaporating bins' driving forces averaged with their volatile_s as weights; 1 where none of their volatile_s is positive (the Fortran's 'never used' value)."},
    "alpha_s": {"type": "unknown", "units": "1", "shape": ["lev", "bin", "gas"],
                "description": ("The share of its volatile_s a bin's solid may lose in one sub-step: |avg_df_s| over volatile_s times n_evap_s, at most 1, "
                                "and 1 where HNO3 displaces HCl (dry_case3a) or volatile_s is 0. Read only where flux_s < 0.")},
    "evap_max_s": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "gas"],
                   "description": "alpha_s vol_s: the most an all-solid bin's solid may lose of the gas's ion in one sub-step, h_s_i_m |flux_s| of ASTEM_calculate_dtmax."},
    "flux_s_capped": {"type": "unknown", "units": "nmol/(m^3*s)", "shape": ["lev", "bin", "gas"],
                      "description": ("The solid flux ASTEM applies over a sub-step of dt_sub: flux_s, but an evaporating one no faster than evap_max_s "
                                      "over the sub-step, max(flux_s, -evap_max_s/dt_sub) (ASTEM_semi_volatiles: h_flux_s = min(h_s_i_m, dtmax) flux_s for flux_s < 0). "
                                      "flux_s where dt_sub is 0.")},
}, "flux_s")
fs = ix("flux_s", "k", "b", "g")
ev = op("<", ix("flux_s", "k", "b", "g"), 0.0)
set_eqs(m, [
    {"lhs": "df_s", "rhs": faq(["k", "b", "g"], {"k": "lev", "b": "bin", "g": "gas"},
        op("*", ix("route_solid", "k", "b"),
           ife(op("==", "g", 2), ix("df_s_hno3", "k", "b"), ife(op("==", "g", 3), ix("df_s_hcl", "k", "b"), ife(op("==", "g", 4), ix("df_s_nh3", "k", "b"), 0.0)))))},
    {"lhs": "vol_s", "rhs": faq(["k", "b", "g"], {"k": "lev", "b": "bin", "g": "gas"},
        ife(op("==", "g", 2), ix("nh4no3_s", "k", "b"),
            ife(op("==", "g", 3), ife(op(">", ix("dry_case3a", "k", "b"), 0.5), ix("cl_s", "k", "b"), ix("nh4cl_s", "k", "b")),
                ife(op("==", "g", 4), op("+", ix("nh4cl_s", "k", "b"), ix("nh4no3_s", "k", "b")), 0.0))))},
    {"lhs": "n_evap_s", "rhs": faq(["k", "g"], {"k": "lev", "g": "gas", "b": "bin"}, ife(ev, 1.0, 0.0), "+")},
    {"lhs": "avg_df_s", "rhs": faq(["k", "g"], {"k": "lev", "g": "gas"},
        ife(op(">", faq([], {"b": "bin"}, ife(ev, ix("vol_s", "k", "b", "g"), 0.0), "+"), 0.0),
            op("/", faq([], {"b": "bin"}, ife(ev, op("*", ix("vol_s", "k", "b", "g"), ix("df_s", "k", "b", "g")), 0.0), "+"),
                    faq([], {"b": "bin"}, ife(ev, ix("vol_s", "k", "b", "g"), 0.0), "+")),
            1.0))},
    {"lhs": "alpha_s", "rhs": faq(["k", "b", "g"], {"k": "lev", "b": "bin", "g": "gas"},
        ife(op(">", ix("dry_case3a", "k", "b"), 0.5), 1.0,
            ife(op(">", op("*", ix("vol_s", "k", "b", "g"), ix("n_evap_s", "k", "g")), 0.0),
                op("min", op("/", op("abs", ix("avg_df_s", "k", "g")), op("*", ix("vol_s", "k", "b", "g"), ix("n_evap_s", "k", "g"))), 1.0),
                1.0)))},
    {"lhs": "evap_max_s", "rhs": op("*", "alpha_s", "vol_s")},
    {"lhs": "flux_s_capped", "rhs": faq(["k", "b", "g"], {"k": "lev", "b": "bin", "g": "gas"},
        ife(op("<", op("*", fs, "dt_sub"), op("neg", ix("evap_max_s", "k", "b", "g"))),
            op("neg", op("/", ix("evap_max_s", "k", "b", "g"), ife(op(">", "dt_sub", 0.0), "dt_sub", 1.0))),
            fs))},
], "flux_s")
daer = next(e for e in m["equations"] if e["lhs"] == "daer")
s = json.dumps(daer)
s = s.replace('{"op": "index", "args": ["cond_s", "k", "b", "g"]}', '{"op": "index", "args": ["flux_s_capped", "k", "b", "g"]}')
replace_eq(m, json.loads(s))
V = m["variables"]
V["daer"]["description"] = (
    "Rate into each bin of the ion each gas condenses into (H2SO4 -> SO4, HNO3 -> NO3, HCl -> Cl, NH3 -> NH4, MSA -> MSA, one nmol for one nmol), "
    "into the bin's total phase: gas kg for the non-volatile H2SO4 and MSA in every bin holding aerosol; for HNO3, HCl and NH3 the solid surface's "
    "rate in an all-solid bin, with an evaporating solid capped over the sub-step dt_sub (flux_s_capped; uncapped at the default dt_sub = 0), "
    "the liquid surface's in an all-liquid bin or a mixed bin without solid NH4NO3/NH4Cl, the mixed surface's in a mixed bin with them "
    "(route_mix: ASTEM_flux_mix), and zero in a bin without aerosol.")
desc = d["metadata"]["description"]
CAP = ("\n\nTHE SOLID-EVAPORATION CAP (2026-12-07). ASTEM_semi_volatiles moves an all-solid bin's solid by min(h_s_i_m, dtmax) flux_s "
       "where flux_s < 0 (and by dtmax flux_s where it condenses), h_s_i_m from ASTEM_calculate_dtmax: the bins whose solid evaporates a gas "
       "share its gas-side deficit, each losing at most alpha volatile_s in one sub-step (alpha_s, vol_s, evap_max_s). As a rate over a "
       "sub-step of dt_sub that is flux_s_capped = max(flux_s, -evap_max_s/dt_sub), which daer uses on the solid route. dt_sub is the sub-step's "
       "length, a parameter a run binds to its ASTEM node's interval; at its default 0 (the instantaneous rate) the cap never acts. "
       "A mixed bin's solid flux (ASTEM_flux_mix) is not separated from its liquid one here, so its cap is not applied (the chem_opt = 170 "
       "column never reaches route_mix). WRF then floors the solid at zero, a clip of the step this does not write.")
desc = desc.replace(CAP, "")
i = desc.index("\n\nAXES.")
d["metadata"]["description"] = desc[:i] + CAP + desc[i:]
save(p, d, nl)

# ---------------------------------------------------------------- Sol -> Rates edges
def cap_edges(rates):
    return [
        {"type": "variable_map", "from": "Sol.df_hno3", "to": f"{rates}.df_s_hno3", "transform": "param_to_var", "lifting": "pointwise",
         "description": "each bin's solid-surface driving forces and idry_case3a, which the solid-evaporation cap reads"},
        {"type": "variable_map", "from": "Sol.df_hcl", "to": f"{rates}.df_s_hcl", "transform": "param_to_var", "lifting": "pointwise"},
        {"type": "variable_map", "from": "Sol.df_nh3", "to": f"{rates}.df_s_nh3", "transform": "param_to_var", "lifting": "pointwise"},
        {"type": "variable_map", "from": "Sol.dry_case3a", "to": f"{rates}.dry_case3a", "transform": "param_to_var", "lifting": "pointwise"},
    ]


for rel, rates in (("couplings/lib/mosaic_gas_particle_processes.esm", "Rates"), ("couplings/mosaic_astem_rates.esm", "AstemRates")):
    p = D / rel
    if not p.exists():
        continue
    d, nl = load(p)
    set_edges(d, cap_edges(rates), lambda c: c.get("from") == "Sol.cond_nh3")
    save(p, d, nl)

# ---------------------------------------------------------------- eqatmchem_scm_aerosol.esm
p = D / "couplings/eqatmchem_scm_aerosol.esm"
d, nl = load(p)
mods = {}
for k, x in d["models"].items():
    if k == "FormElec":
        continue
    mods[k] = x
    if k == "Conform":
        mods["FormElec"] = {"ref": "../components/aerosol/mosaic/conform_electrolytes.esm", "bindings": {"NLEV": "NLEV", "NBIN": "NBIN"}}
d["models"] = mods
A = d["models"]["Aerosol"]
FE = ("form_electrolytes after each ASTEM sub-step (FormElec, a second mount of conform_electrolytes.esm)")
set_vars(A, {
    "phase_state": {"type": "parameter", "units": "1", "shape": ["lev", "bin"],
                    "description": "Coupling target: Ps.state, jaerosolstate of each section (1 all solid, 2 all liquid, 3 mixed)."},
    "fe_jp": {"type": "unknown", "units": "1", "shape": ["lev", "bin"],
              "description": ("The form_electrolytes call that leaves each section's totals after an ASTEM sub-step (FormElec.form_jp): 1 (jsolid) for an "
                              "all-solid section, 3 (jtotal) otherwise. ASTEM_semi_volatiles calls form_electrolytes by jphase, which ASTEM_flux sets from "
                              "jaerosolstate at the sub-step's start: jsolid for an all-solid bin, jliquid for an all-liquid one and for a mixed one "
                              "without solid NH4NO3 or NH4Cl, and for a mixed one with them jsolid, jliquid or jtotal as ASTEM_flux_mix decides; then "
                              "form_electrolytes(jtotal) on the sum of the phases. The state holds totals only, so a section that is not all solid "
                              "gets form_electrolytes(jtotal) of its totals. On the ASTEM tape of step 364 (all 616 sub-step records of the 59 levels, "
                              "data/eqwefic/chem170_full/mosaic/astem_ph363.tape.gz, records PH0 and PH2) that reproduces WRF's totals and gases after the call to 2e-16 of the "
                              "section's amounts on every all-solid, all-liquid and mixed section: there every mixed section is jphase = jliquid, whose "
                              "solid form_electrolytes leaves alone. A mixed section whose solid holds ions no salt can take (only after "
                              "ASTEM_flux_mix's jsolid or jtotal update floors a solid ion at zero) would have them degassed in WRF and kept here. "
                              "Ps.state is read at the state the map sees, with the sub-step's MESA solution and water activity.")},
    "fe_gas_in": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "gas"],
                  "description": ("The gases each section's form_electrolytes call sees (FormElec.g_in): the cell's gases plus what the sections before it "
                                  "degassed, HCl clipped at zero after a chloride deficit, as GasParticle.gas_bin carries them for conform_electrolytes "
                                  "(the reflected walk h_b = S_b - min(0, min over j <= b of S_j)).")},
    "fe_hcl_step": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin"],
                    "description": "What section b's form_electrolytes does to gas HCl before the clip: its chloride deficit (negative) in the sulfate-poor domain, else the chloride it degasses."},
    "fe_hcl_before": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin"],
                      "description": "Gas HCl plus the steps of the sections before b, without the clip."},
    "fe_a": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "sp"],
             "description": "Coupling target: FormElec.a, the totals form_electrolytes leaves after an ASTEM sub-step (sp order SO4, NO3, Cl, NH4, MSA, Na, Ca)."},
    "fe_g": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "gas"],
             "description": "Coupling target: FormElec.g, the gases after each section's form_electrolytes call."},
    "fe_poor": {"type": "parameter", "units": "1", "shape": ["lev", "bin"], "description": "Coupling target: FormElec.poor, 1 in the sulfate-poor domain."},
    "fe_cl_def": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin"], "description": "Coupling target: FormElec.cl_def, Cl less NaCl (negative: a chloride deficit form_nacl takes from gas HCl)."},
    "fe_dg_hno3": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin"], "description": "Coupling target: FormElec.dg_hno3, the nitrate degassed."},
    "fe_dg_hcl": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin"], "description": "Coupling target: FormElec.dg_hcl, the chloride degassed."},
    "fe_dg_nh3": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin"], "description": "Coupling target: FormElec.dg_nh3, the ammonium degassed."},
    "gas_cell_bg": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "gas"],
                    "description": "Coupling target: Rates.gas_bg, the cell's five condensing gases on lev x bin x gas (the same at every section)."},
    "gas_formed": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "gas"],
                   "description": "What form_electrolytes after an ASTEM sub-step moves to each gas over the cell's sections: the sum over sections of FormElec.g - FormElec.g_in."},
    "r_formed": {"type": "unknown", "units": "mol/mol", "shape": ["lev", "bin", "comp"],
                 "description": ("The state after " + FE + ": each section's NO3, Cl and NH4 the totals FormElec leaves (FormElec.a / conv1a), every other "
                                 "component unchanged, as r_conformed. ASTEM_semi_volatiles applies it to every bin after each sub-step: it clips negative "
                                 "amounts, re-forms the salts, degasses the ammonium no salt can take, and in an all-solid section also the nitrate and "
                                 "chloride (in the others they stay as dissolved acids). A map's source: a WRF-Chem comparison's run config applies it "
                                 "after the ASTEM leaf of each sub-step.")},
    "hno3_formed": {"type": "unknown", "units": "None", "shape": ["lev"],
                    "description": "CBMZColumn.HNO3 after " + FE + ", in CBM-Z's units: the gas plus gas_formed converted as Join hands ASTEM's exchange to CBM-Z (/conv1a, *factgas*conv). A map's source, with r_formed."},
    "hcl_formed": {"type": "unknown", "units": "None", "shape": ["lev"],
                   "description": "CBMZColumn.HCl after " + FE + ", in CBM-Z's units, as hno3_formed. A map's source, with r_formed."},
    "nh3_formed": {"type": "unknown", "units": "None", "shape": ["lev"],
                   "description": "CBMZColumn.NH3 after " + FE + ", in CBM-Z's units, as hno3_formed. A map's source, with r_formed."},
}, "nh3_seeded")
# the units of the CBM-Z map sources follow the existing *_conformed ones
for v in ("hno3_formed", "hcl_formed", "nh3_formed"):
    if "units" in A["variables"]["hno3_conformed"]:
        A["variables"][v]["units"] = A["variables"]["hno3_conformed"]["units"]
    else:
        A["variables"][v].pop("units", None)
cb = lambda g, x: faq(["k"], {"k": "lev"}, op("+", ix(x, "k"), op("*", op("/", ix("gas_formed", "k", g), ix("conv1a", "k")), "factgas", ix("cbmz_conv", "k"))))
rc = lambda c, s, k="k", b="b": op("/", ix("fe_a", k, b, s), ix("conv1a", k))
set_eqs(A, [
    {"lhs": "fe_jp", "rhs": ife(op("==", "phase_state", 1.0), 1.0, 3.0)},
    {"lhs": "fe_hcl_step", "rhs": faq(["k", "b"], {"k": "lev", "b": "bin"},
        ife(op("and", op(">", ix("fe_poor", "k", "b"), 0.5), op("<", ix("fe_cl_def", "k", "b"), 0.0)),
            ix("fe_cl_def", "k", "b"), ix("fe_dg_hcl", "k", "b")))},
    {"lhs": "fe_hcl_before", "rhs": faq(["k", "b"], {"k": "lev", "b": "bin"},
        op("+", ix("gas_cell_bg", "k", "b", 3), faq([], {"j": "bin"}, ife(op("<", "j", "b"), ix("fe_hcl_step", "k", "j"), 0.0))))},
    {"lhs": "fe_gas_in", "rhs": faq(["k", "b", "g"], {"k": "lev", "b": "bin", "g": "gas"},
        ife(op("==", "g", 2), op("+", ix("gas_cell_bg", "k", "b", "g"), faq([], {"j": "bin"}, ife(op("<", "j", "b"), ix("fe_dg_hno3", "k", "j"), 0.0))),
            ife(op("==", "g", 4), op("+", ix("gas_cell_bg", "k", "b", "g"), faq([], {"j": "bin"}, ife(op("<", "j", "b"), ix("fe_dg_nh3", "k", "j"), 0.0))),
                ife(op("==", "g", 3), op("-", ix("fe_hcl_before", "k", "b"),
                                         op("min", 0.0, faq([], {"j": "bin"}, ife(op("<=", "j", "b"), ix("fe_hcl_before", "k", "j"), ix("fe_hcl_before", "k", 1)), "min"))),
                    ix("gas_cell_bg", "k", "b", "g")))))},
    {"lhs": "gas_formed", "rhs": faq(["k", "g"], {"k": "lev", "g": "gas", "b": "bin"},
        op("-", ix("fe_g", "k", "b", "g"), ix("fe_gas_in", "k", "b", "g")), "+")},
    {"lhs": "r_formed", "rhs": faq(["k", "b", "c"], {"k": "lev", "b": "bin", "c": "comp"},
        ife(op("==", "c", 2), rc(2, 2), ife(op("==", "c", 3), rc(3, 3), ife(op("==", "c", 5), rc(5, 4), ix("r", "k", "b", "c")))))},
    {"lhs": "hno3_formed", "rhs": cb(2, "x_hno3")},
    {"lhs": "hcl_formed", "rhs": cb(3, "x_hcl")},
    {"lhs": "nh3_formed", "rhs": cb(4, "x_nh3")},
], "nh3_seeded")
EDGES = [
    {"type": "variable_map", "from": "GasParticle.conform_in", "to": "FormElec.a_in", "transform": "param_to_var",
     "description": "form_electrolytes after each ASTEM sub-step: the state's totals"},
    {"type": "variable_map", "from": "Aerosol.fe_gas_in", "to": "FormElec.g_in", "transform": "param_to_var",
     "description": "the gases each section's call sees, carried from section to section"},
    {"type": "variable_map", "from": "Aerosol.fe_jp", "to": "FormElec.form_jp", "transform": "param_to_var",
     "description": "form_electrolytes(jsolid) for an all-solid section, (jtotal) otherwise"},
    {"type": "variable_map", "from": "FormElec.a", "to": "Aerosol.fe_a", "transform": "param_to_var",
     "description": "the totals form_electrolytes leaves after an ASTEM sub-step"},
    {"type": "variable_map", "from": "FormElec.g", "to": "Aerosol.fe_g", "transform": "param_to_var"},
    {"type": "variable_map", "from": "FormElec.poor", "to": "Aerosol.fe_poor", "transform": "param_to_var"},
    {"type": "variable_map", "from": "FormElec.cl_def", "to": "Aerosol.fe_cl_def", "transform": "param_to_var"},
    {"type": "variable_map", "from": "FormElec.dg_hno3", "to": "Aerosol.fe_dg_hno3", "transform": "param_to_var"},
    {"type": "variable_map", "from": "FormElec.dg_hcl", "to": "Aerosol.fe_dg_hcl", "transform": "param_to_var"},
    {"type": "variable_map", "from": "FormElec.dg_nh3", "to": "Aerosol.fe_dg_nh3", "transform": "param_to_var"},
    {"type": "variable_map", "from": "Ps.state", "to": "Aerosol.phase_state", "transform": "param_to_var",
     "description": "jaerosolstate, which sets each section's form_electrolytes call"},
    {"type": "variable_map", "from": "Rates.gas_bg", "to": "Aerosol.gas_cell_bg", "transform": "param_to_var",
     "description": "the cell's gases, which the first section's form_electrolytes call sees"},
]
set_edges(d, EDGES, lambda c: c.get("to") == "Aerosol.conform_g_in")
desc = d["metadata"]["description"]
DOC = (" FORM_ELECTROLYTES AFTER EACH ASTEM SUB-STEP (2026-12-07): ASTEM_semi_volatiles calls form_electrolytes on every bin after each "
       "sub-step (module_mosaic_therm.F, after the sub-step's update): it clips negative amounts, re-forms the salts and degasses the "
       "ammonium no salt can take, and in an all-solid bin also the nitrate and chloride, which stay as dissolved acids in the others. "
       "FormElec, a second mount of conform_electrolytes.esm with form_jp = 1 (jsolid) on all-solid sections and 3 (jtotal) elsewhere "
       "(Aerosol.fe_jp), gives it as the map sources Aerosol.r_formed, hno3_formed, hcl_formed and nh3_formed, which a WRF-Chem "
       "comparison's run config applies after the ASTEM leaf of each sub-step. Without it a linearized sub-step keeps a sulfate-rich "
       "solid section's ammonia uptake (kg NH3) going past neutralization for the whole sub-step.")
DOC_OLD = DOC
DOC = DOC + (" Mixed sections get jtotal on their totals, which reproduces WRF's call on every record of the step-364 "
             "ASTEM tape; where it would not, see Aerosol.fe_jp. The solid-evaporation cap of astem_rate_assembly.esm reads its "
             "sub-step from Rates.dt_sub, which the same run config binds to the ASTEM leaf's interval.")
d["metadata"]["description"] = desc.replace(DOC, "").replace(DOC_OLD, "") + DOC
save(p, d, nl)
print("ok", D)
