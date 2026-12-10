"""Re-form the solid electrolytes after an ASTEM sub-step that integrated a section in both phases, as WRF-Chem does
(EqWeFiC branch mixed-solid-reform, stacked on update-phase-wrf-logic).

usage: python3 add_mixed_solid_reform.py <dir>      (<dir>: an EqWeFiC checkout or a case copied from one; idempotent)

WRF-Chem (module_mosaic_therm.F). A mixed section holding solid NH4NO3 or NH4Cl takes ASTEM_flux_mix's route: its
solid surface exchanges through flux_s (cases 3 and 4 wholly; 4a the solid NH4NO3, 4b the solid NH4Cl), its liquid
through flux_l (4a the liquid NH4Cl, 4b the liquid NH4NO3), and jphase is jtotal where both exchange. In
ASTEM_semi_volatiles every bin's solid gets aer(iv, jsolid) += h flux_s (an evaporating one capped by
ASTEM_calculate_dtmax's h_s_i_m, which with the sub-step limit counts EVERY bin's flux_s, mixed ones included);
then, for jtotal, form_electrolytes(jsolid) on the solid and form_electrolytes(jliquid) on the liquid, the phases are
summed, and form_electrolytes(jtotal) runs on the total. The phase update's MESA_PTC then starts from the re-formed
solid electrolytes (electrolyte(:, jsolid)), not from those before the sub-step.

What it edits:
  components/aerosol/mosaic/astem_mixed_surface_equilibrium.esm  cond_s_hno3, cond_s_hcl, cond_s_nh3: the solid
      surface's share of the mixed bin's rates (case 3, 4: all; 4a: HNO3 and NH3 of the solid NH4NO3; 4b: HCl and
      NH3 of the solid NH4Cl; wet: none).
  components/aerosol/mosaic/astem_rate_assembly.esm  cond_ms (that share, gas axis); flux_s = route_solid cond_s +
      route_mix cond_ms, so the solid-evaporation cap, its weights (n_evap_s, avg_df_s) and the sub-step limit count
      mixed bins as WRF-Chem does; df_s on both routes; a mixed bin's daer and flux_x are its capped solid flux plus
      its liquid share (cond_m - cond_ms).
  couplings/lib/mosaic_gas_particle_processes.esm  Mix.cond_s_* -> Rates.cond_ms_*.
  couplings/eqatmchem_scm_aerosol.esm
      phase_mix_sub (held): 1 where the sub-step integrates the section on the mixed route (a map writes
        Rates.route_mix at the sub-step's start);
      r_solid (state, mol/mol): the section's solid phase over the sub-step, written at its start from the solid
        ions (r_solid_start, GasParticle.aer_s) and advanced by the ASTEM leaf with the capped solid fluxes
        (dr_solid);
      FormElecS, FormElecL: two more mounts of conform_electrolytes.esm, form_electrolytes(jsolid) of r_solid and
        form_electrolytes(jliquid) of the rest; FormElec (jtotal) then reads their sum and the gases FormElecL left
        on mixed-route sections (fe_a_in, fe_g_in), the totals elsewhere as before;
      fe_gas_in, fe_hcl_before: the running sums of earlier sections' degassing count the solid and liquid calls of
        mixed-route sections too, and HCl's clip at zero applies at each of their call boundaries;
      elec_s_reformed: FormElecS's salts, the phase update's MESA start on mixed-route sections.
  couplings/mosaic_mesa_equilibrium.esm  Mesa.reform, Mesa.e_salt_reformed (parameters); e_salt_update reads them.
The couplings into Mesa (Aerosol.phase_mix_sub -> Mesa.reform, Aerosol.elec_s_reformed -> Mesa.e_salt_reformed)
go where a run mounts MESA's unknown (make_aerosol_case.py), as Mesa.deliquesce's does.
"""
import sys
from pathlib import Path

D = Path(sys.argv[1])
sys.path.insert(0, str(Path(__file__).resolve().parent))
from add_mesa_update_restart_lib import ix, op, ife, faq, load, save, set_vars, set_eqs, set_coupling  # noqa: E402


def gt(a, b=0.0):
    return op(">", a, b)


# ------------------------------------------------------------------ mixed surface: the solid share
p = D / "components/aerosol/mosaic/astem_mixed_surface_equilibrium.esm"
doc, fmt = load(p)
mn = next(iter(doc["models"]))
m = doc["models"][mn]
share = ("The solid surface's share of {g}: ASTEM_flux_mix puts mixed cases 3 and 4 wholly on the solid surface "
         "(ASTEM_flux_dry_case3a/3b, _case4), case 4a's solid NH4NO3 (ASTEM_flux_dry_case4a: HNO3 and NH3) and case "
         "4b's solid NH4Cl (ASTEM_flux_dry_case4b: HCl and NH3) on it, and their liquid NH4Cl / NH4NO3 "
         "(ASTEM_flux_wet_case3b / 3a) and a wet bin (cases 1, 2) on the liquid. WRF-Chem adds it to the solid phase "
         "(aer(iv, jsolid) += h flux_s) and counts it in the solid-evaporation cap. {rest}")
set_vars(m, {
    "cond_s_hno3": {"type": "unknown", "units": "nmol/(m^3*s)", "description": share.format(
        g="cond_hno3", rest="Case 3: acid_hno3; 4: scale4 f4a; 4a: f4a; 4b and wet: 0.")},
    "cond_s_hcl": {"type": "unknown", "units": "nmol/(m^3*s)", "description": share.format(
        g="cond_hcl", rest="Case 3: f3b - acid_hno3; 4: scale4 f4b; 4b: f4b; 4a and wet: 0.")},
    "cond_s_nh3": {"type": "unknown", "units": "nmol/(m^3*s)", "description": share.format(
        g="cond_nh3", rest="Case 3: f3b; 4: scale4 nh3_need; 4a: f4a; 4b: f4b; wet: 0.")},
}, "cond_nh3")


def cases(c3, c4, c4a, c4b):
    return ife(gt("wet"), 0.0, ife(gt("case3"), c3, ife(gt("case4"), c4, ife(gt("case4a"), c4a, ife(gt("case4b"), c4b, 0.0)))))


set_eqs(m, [
    {"lhs": "cond_s_hno3", "rhs": cases("acid_hno3", op("*", "scale4", "f4a"), "f4a", 0.0)},
    {"lhs": "cond_s_hcl", "rhs": cases(op("+", op("-", "acid_hno3"), "f3b"), op("*", "scale4", "f4b"), 0.0, "f4b")},
    {"lhs": "cond_s_nh3", "rhs": cases("f3b", op("*", "scale4", "nh3_need"), "f4a", "f4b")},
], "cond_nh3")
save(p, doc, fmt)

# ------------------------------------------------------------------ rate assembly
p = D / "components/aerosol/mosaic/astem_rate_assembly.esm"
doc, fmt = load(p)
mn = next(iter(doc["models"]))
m = doc["models"][mn]
V = m["variables"]
set_vars(m, {
    f"cond_ms_{g}": {"type": "parameter", "units": "nmol/(m^3*s)", "shape": ["lev", "bin"], "default": 0.0,
                     "description": f"The mixed surface's solid share of the {g.upper() if g != 'hcl' else 'HCl'} rate "
                                    f"(astem_mixed_surface_equilibrium.esm cond_s_{g})."}
    for g in ("hno3", "hcl", "nh3")}, "cond_m_nh3")
set_vars(m, {"cond_ms": {
    "type": "unknown", "units": "nmol/(m^3*s)", "shape": ["lev", "bin", "gas"],
    "description": "The mixed surface's solid share of each gas's rate on the gas axis (zero for H2SO4 and MSA): what "
                   "a mixed-route bin's solid phase exchanges (WRF-Chem's flux_s on ASTEM_flux_mix's route)."}}, "cond_m")
gaxis = lambda name3: faq(["k", "b", "g"], {"k": "lev", "b": "bin", "g": "gas"}, ix({
    "op": "makearray", "args": [], "regions": [[[1, 1]], [[2, 2]], [[3, 3]], [[4, 4]], [[5, 5]]],
    "values": [0.0, ix(name3[0], "k", "b"), ix(name3[1], "k", "b"), ix(name3[2], "k", "b"), 0.0]}, "g"))
both = op("+", ix("route_solid", "k", "b"), ix("route_mix", "k", "b"))
new_eqs = [{"lhs": "cond_ms", "rhs": gaxis(["cond_ms_hno3", "cond_ms_hcl", "cond_ms_nh3"])}]
for e in m["equations"]:
    if e["lhs"] == "flux_s":
        e["rhs"] = faq(["k", "b", "g"], {"k": "lev", "b": "bin", "g": "gas"},
                       op("+", op("*", ix("route_solid", "k", "b"), ix("cond_s", "k", "b", "g")),
                          op("*", ix("route_mix", "k", "b"), ix("cond_ms", "k", "b", "g"))))
    if e["lhs"] == "df_s":
        ex = e["rhs"]["expr"]
        if ex["args"][0] == ix("route_solid", "k", "b"):
            ex["args"][0] = both
    if e["lhs"] in ("daer", "flux_x"):
        def fix(n):
            if isinstance(n, dict):
                if (n.get("op") == "ifelse" and n["args"][0] == op("==", ix("route_mix", "k", "b"), 1.0)
                        and n["args"][1] == ix("cond_m", "k", "b", "g")):
                    n["args"][1] = op("+", ix("flux_s_capped", "k", "b", "g"),
                                      op("-", ix("cond_m", "k", "b", "g"), ix("cond_ms", "k", "b", "g")))
                for v in n.values():
                    fix(v)
            elif isinstance(n, list):
                for v in n:
                    fix(v)
        fix(e["rhs"])
set_eqs(m, new_eqs, "cond_m")
V = m["variables"]
V["flux_s"]["description"] = (
    "ASTEM's solid-surface flux flux_s(iv, ibin): cond_s on an all-solid bin (route_solid), the mixed surface's solid "
    "share cond_ms on a mixed-route bin (route_mix, ASTEM_flux_mix), 0 elsewhere. ASTEM_calculate_dtmax and the "
    "solid-evaporation cap count every bin's flux_s, mixed ones included.")
V["df_s"]["description"] = (
    "ASTEM's solid-surface driving force df_gas_s(iv, ibin) on an all-solid or mixed-route bin, on the gas axis "
    "(0 for H2SO4 and MSA, and on the liquid route). Read only where flux_s < 0.")
V["daer"]["description"] = V["daer"]["description"].replace(
    "the mixed surface's in a mixed bin with them (route_mix: ASTEM_flux_mix)",
    "the mixed surface's in a mixed bin with them (route_mix: ASTEM_flux_mix), its solid share capped as an "
    "all-solid bin's (flux_s_capped) plus its liquid share (cond_m - cond_ms)")
V["flux_x"]["description"] = V["flux_x"]["description"].replace(
    "a mixed bin's rate.", "a mixed bin's capped solid share plus its liquid share.")
save(p, doc, fmt)

# ------------------------------------------------------------------ lib coupling Mix -> Rates
p = D / "couplings/lib/mosaic_gas_particle_processes.esm"
doc, fmt = load(p)
set_coupling(doc, [
    {"type": "variable_map", "from": f"Mix.cond_s_{g}", "to": f"Rates.cond_ms_{g}", "transform": "param_to_var",
     "lifting": "pointwise", **({"description": "each mixed bin's solid share (flux_s on ASTEM_flux_mix's route)"}
                                if g == "hno3" else {})}
    for g in ("hno3", "hcl", "nh3")], lambda c: c.get("to") == "Rates.cond_m_nh3")
save(p, doc, fmt)

# ------------------------------------------------------------------ Mesa: restart from the re-formed solid
p = D / "couplings/mosaic_mesa_equilibrium.esm"
doc, fmt = load(p)
m = doc["models"]["Mesa"]
set_vars(m, {
    "reform": {"type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
               "description": "1 where the ASTEM sub-step integrated the section on the mixed route (ASTEM_flux_mix), "
                             "whose solid electrolytes form_electrolytes(jsolid) re-formed after the sub-step's solid "
                             "fluxes: the phase update's MESA_PTC starts from those (e_salt_reformed)."},
    "e_salt_reformed": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "salt"], "default": 0.0,
                        "description": "The fifteen soluble salts form_electrolytes(jsolid) re-formed from the solid "
                                       "phase after the sub-step (read where reform is 1)."},
}, "deliquesce")
for e in m["equations"]:
    if e["lhs"] == "e_salt_update":
        ex = e["rhs"]["expr"]
        dq = ex["args"][0]
        ex["args"][2] = ife(op(">", ix("reform", "k", "b"), 0.5), ix("e_salt_reformed", "k", "b", "s"),
                            ix("e_salt", "k", "b", "s"))
m["variables"]["e_salt_update"]["description"] = m["variables"]["e_salt_update"]["description"].split(" ON THE MIXED")[0] + (
    " ON THE MIXED ROUTE (reform, 2026-12-08): the salts form_electrolytes(jsolid) re-formed from the solid phase after "
    "the sub-step's solid fluxes (e_salt_reformed), which is what electrolyte(:, jsolid) holds when MESA_PTC starts.")
save(p, doc, fmt)

# ------------------------------------------------------------------ the aerosol coupling
p = D / "couplings/eqatmchem_scm_aerosol.esm"
doc, fmt = load(p)
for nm in ("FormElecS", "FormElecL"):
    doc["models"][nm] = {"ref": "../components/aerosol/mosaic/conform_electrolytes.esm",
                         "bindings": {"NLEV": "NLEV", "NBIN": "NBIN"}}
a = doc["models"]["Aerosol"]
KB = {"k": "lev", "b": "bin"}
COMP_OF_ION = {1: 1, 2: 2, 3: 3, 4: 6, 5: 4, 6: 7, 7: 8, 8: 9}   # comp <- GasParticle.aer_s ion (so4 no3 cl nh4 msa co3 na ca oin)
COMP_OF_SP = {1: 1, 2: 2, 3: 3, 4: 5, 6: 6, 7: 7}                # sp (so4 no3 cl nh4 msa na ca) <- comp
set_vars(a, {
    "phase_mix_sub": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
        "description": "HELD (no tendency): 1 where the current ASTEM sub-step integrates the section on the mixed route "
                       "(ASTEM_flux_mix: a mixed section holding solid NH4NO3 or NH4Cl, Rates.route_mix), written by a "
                       "map at the sub-step's start. There form_electrolytes after the sub-step runs on each phase "
                       "before the total (fe_a_in), and the phase update's MESA starts from the re-formed solid "
                       "(Mesa.reform, coupled where a run mounts MESA's unknown)."},
    "r_solid": {
        "type": "unknown", "units": "mol/mol", "shape": ["lev", "bin", "comp"], "default": 0.0,
        "description": "The section's SOLID phase over an ASTEM sub-step, components as r: written by a map at the "
                       "sub-step's start (r_solid_start, aer(:, jsolid)) and advanced by the ASTEM leaf with the "
                       "solid fluxes (dr_solid), as ASTEM_semi_volatiles adds h flux_s to aer(iv, jsolid). Read after "
                       "the sub-step on mixed-route sections (phase_mix_sub). In mol/mol, as r."},
    "r_solid_start": {
        "type": "unknown", "units": "mol/mol", "shape": ["lev", "bin", "comp"],
        "description": "The solid phase at the state, aer(:, jsolid) (GasParticle.aer_s: MESA's solid on path 6, "
                       "aerosol_phase_state's otherwise) in r's components: a map's source for r_solid."},
    "aer_s_in": {
        "type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "ion"], "default": 0.0,
        "description": "Coupling target: GasParticle.aer_s, the solid ions (so4 no3 cl nh4 msa co3 na ca oin)."},
    "flux_s_sub": {
        "type": "parameter", "units": "nmol/(m^3*s)", "shape": ["lev", "bin", "gas"], "default": 0.0,
        "description": "Coupling target: Rates.flux_s_capped, the solid flux ASTEM applies over the sub-step."},
    "dr_solid": {
        "type": "unknown", "units": "1/s", "shape": ["lev", "bin", "comp"],
        "description": "The solid phase's tendency in the ASTEM leaf: the capped solid fluxes of HNO3, HCl and NH3 "
                       "into NO3, Cl and NH4, over conv1a (Rates.flux_s_capped)."},
    "fe_tot_in": {
        "type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "sp"], "default": 0.0,
        "description": "Coupling target: GasParticle.conform_in, the totals in conform_electrolytes' sp order."},
    "fes_a_in": {
        "type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "sp"],
        "description": "The solid phase after the sub-step, r_solid conv1a in sp order: FormElecS's input, "
                       "form_electrolytes(jsolid)."},
    "fel_a_in": {
        "type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "sp"],
        "description": "The liquid phase after the sub-step, the totals less the solid: FormElecL's input, "
                       "form_electrolytes(jliquid)."},
    "fes_jp": {"type": "unknown", "units": "1", "shape": ["lev", "bin"],
               "description": "1: FormElecS is form_electrolytes(jsolid)."},
    "fel_jp": {"type": "unknown", "units": "1", "shape": ["lev", "bin"],
               "description": "2: FormElecL is form_electrolytes(jliquid)."},
    "fes_a": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "sp"], "default": 0.0,
              "description": "Coupling target: FormElecS.a."},
    "fes_g": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "gas"], "default": 0.0,
              "description": "Coupling target: FormElecS.g, the gases after form_electrolytes(jsolid)."},
    "fes_elec": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "el"], "default": 0.0,
                 "description": "Coupling target: FormElecS.elec, the re-formed solid electrolytes."},
    "fel_a": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "sp"], "default": 0.0,
              "description": "Coupling target: FormElecL.a."},
    "fel_g": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "gas"], "default": 0.0,
              "description": "Coupling target: FormElecL.g, the gases after form_electrolytes(jliquid)."},
    "fe_a_in": {
        "type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "sp"],
        "description": "FormElec's input (form_electrolytes by fe_jp, the total's call): on a mixed-route section "
                       "(phase_mix_sub) the sum of the phases FormElecS and FormElecL left, as ASTEM_semi_volatiles sums "
                       "aer(jsolid) + aer(jliquid) before form_electrolytes(jtotal); elsewhere the totals."},
    "fe_g_in": {
        "type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "gas"],
        "description": "FormElec's gases: what FormElecL left on a mixed-route section, fe_gas_in elsewhere."},
    "elec_s_reformed": {
        "type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "salt"],
        "description": "The fifteen soluble salts FormElecS re-formed: where the phase update's MESA starts on a "
                       "mixed-route section (Mesa.e_salt_reformed)."},
}, "phase_jhyst_stored")
ions_to_comp = ix({"op": "makearray", "args": [],
                   "regions": [[[c, c]] for c in range(1, 11)],
                   "values": [ix("aer_s_in", "k", "b", COMP_OF_ION[c]) if c in COMP_OF_ION else 0.0
                              for c in range(1, 11)]}, "c")
sp_of = lambda arr, scale: ix({"op": "makearray", "args": [], "regions": [[[s, s]] for s in range(1, 8)],
                               "values": [op("*", ix(arr, "k", "b", COMP_OF_SP[s]), scale) if s in COMP_OF_SP else 0.0
                                          for s in range(1, 8)]}, "s")
KBC = {"k": "lev", "b": "bin", "c": "comp"}
KBS = {"k": "lev", "b": "bin", "s": "sp"}
KBG = {"k": "lev", "b": "bin", "g": "gas"}
mix = op(">", ix("phase_mix_sub", "k", "b"), 0.5)
set_eqs(a, [
    {"lhs": {"op": "D", "args": ["phase_mix_sub"], "wrt": "t"}, "rhs": 0.0},
    {"lhs": {"op": "D", "args": ["r_solid"], "wrt": "t"}, "rhs": "dr_solid"},
    {"lhs": "r_solid_start", "rhs": faq(["k", "b", "c"], KBC, op("/", ions_to_comp, ix("conv1a", "k")))},
    {"lhs": "dr_solid", "rhs": faq(["k", "b", "c"], KBC, op("/", ife(op("==", "c", 2), ix("flux_s_sub", "k", "b", 2),
                                                                     ife(op("==", "c", 3), ix("flux_s_sub", "k", "b", 3),
                                                                         ife(op("==", "c", 5), ix("flux_s_sub", "k", "b", 4), 0.0))),
                                                            ix("conv1a", "k")))},
    {"lhs": "fes_a_in", "rhs": faq(["k", "b", "s"], KBS, sp_of("r_solid", ix("conv1a", "k")))},
    {"lhs": "fel_a_in", "rhs": faq(["k", "b", "s"], KBS, op("-", ix("fe_tot_in", "k", "b", "s"), ix("fes_a_in", "k", "b", "s")))},
    {"lhs": "fes_jp", "rhs": faq(["k", "b"], KB, 1.0)},
    {"lhs": "fel_jp", "rhs": faq(["k", "b"], KB, 2.0)},
    {"lhs": "fe_a_in", "rhs": faq(["k", "b", "s"], KBS, ife(mix, op("+", ix("fes_a", "k", "b", "s"), ix("fel_a", "k", "b", "s")),
                                                            ix("fe_tot_in", "k", "b", "s")))},
    {"lhs": "fe_g_in", "rhs": faq(["k", "b", "g"], KBG, ife(mix, ix("fel_g", "k", "b", "g"), ix("fe_gas_in", "k", "b", "g")))},
    {"lhs": "elec_s_reformed", "rhs": faq(["k", "b", "s"], {"k": "lev", "b": "bin", "s": "salt"}, ix("fes_elec", "k", "b", "s"))},
], "D:phase_jhyst_stored")
# The gases each section's first call sees, loop-free: the cell's gases plus the steps of every earlier call, the
# solid and liquid calls of earlier mixed-route sections included; HCl is clipped at zero after every call (form_nacl's
# deficit), the reflected walk h = S - min(0, min of the partial sums S up to the call) over all earlier calls.
for pre, mod in (("fes", "FormElecS"), ("fel", "FormElecL")):
    set_vars(a, {f"{pre}_{q}": {"type": "parameter", "units": u, "shape": ["lev", "bin"], "default": 0.0,
                               "description": f"Coupling target: {mod}.{q}."}
                 for q, u in (("poor", "1"), ("cl_def", "nmol/m^3"), ("dg_hno3", "nmol/m^3"), ("dg_hcl", "nmol/m^3"),
                              ("dg_nh3", "nmol/m^3"))}, "fe_g_in")
    set_vars(a, {f"{pre}_hcl_step": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin"],
                                     "description": f"What {mod}'s call does to gas HCl before the clip, as fe_hcl_step."}},
             "fe_g_in")
mixj = op(">", ix("phase_mix_sub", "k", "j"), 0.5)
def step_of(pre):
    return faq(["k", "b"], KB, ife(op("and", op(">", ix(f"{pre}_poor", "k", "b"), 0.5), op("<", ix(f"{pre}_cl_def", "k", "b"), 0.0)),
                                   ix(f"{pre}_cl_def", "k", "b"), ix(f"{pre}_dg_hcl", "k", "b")))
earlier = lambda body: {"op": "faq", "output_idx": [], "args": [], "ranges": {"j": {"from": "bin"}}, "reduce": "+",
                        "expr": ife(op("<", "j", "b"), body, 0.0)}
dg_all = lambda q: op("+", ix(f"fe_{q}", "k", "j"), ife(mixj, op("+", ix(f"fes_{q}", "k", "j"), ix(f"fel_{q}", "k", "j")), 0.0))
hcl_all = op("+", ix("fe_hcl_step", "k", "j"), ife(mixj, op("+", ix("fes_hcl_step", "k", "j"), ix("fel_hcl_step", "k", "j")), 0.0))
bj = ix("fe_hcl_before", "k", "j")
# the lowest partial sum at section j's calls: before its first call, and on a mixed-route section after its solid and
# liquid calls (the sum after its last call is the next section's fe_hcl_before)
low_j = ife(mixj, op("min", bj, op("min", op("+", bj, ix("fes_hcl_step", "k", "j")),
                                          op("+", op("+", bj, ix("fes_hcl_step", "k", "j")), ix("fel_hcl_step", "k", "j")))), bj)
set_eqs(a, [
    {"lhs": "fes_hcl_step", "rhs": step_of("fes")},
    {"lhs": "fel_hcl_step", "rhs": step_of("fel")},
], "fe_hcl_step")
for e in a["equations"]:
    if e.get("lhs") == "fe_hcl_before":
        e["rhs"] = faq(["k", "b"], KB, op("+", ix("gas_cell_bg", "k", "b", 3), earlier(hcl_all)))
    if e.get("lhs") == "fe_gas_in":
        e["rhs"] = faq(["k", "b", "g"], KBG, ife(
            op("==", "g", 2), op("+", ix("gas_cell_bg", "k", "b", "g"), earlier(dg_all("dg_hno3"))), ife(
                op("==", "g", 4), op("+", ix("gas_cell_bg", "k", "b", "g"), earlier(dg_all("dg_nh3"))), ife(
                    op("==", "g", 3), op("-", ix("fe_hcl_before", "k", "b"), op("min", 0.0, {
                        "op": "faq", "output_idx": [], "args": [], "ranges": {"j": {"from": "bin"}}, "reduce": "min",
                        "expr": ife(op("<", "j", "b"), low_j, ix("fe_hcl_before", "k", "b"))})),
                    ix("gas_cell_bg", "k", "b", "g")))))
a["variables"]["fe_gas_in"]["description"] = (
    "The gases each section's first form_electrolytes call after a sub-step sees (FormElecS on a mixed-route section, "
    "FormElec elsewhere), as ASTEM_semi_volatiles walks the sections in order with one gas store: the cell's gases plus "
    "what every earlier call degassed (on an earlier mixed-route section its solid, liquid and total calls), HCl "
    "clipped at zero after each call that took a chloride deficit from it (the reflected walk h = S - min(0, min of "
    "the partial sums S at every earlier call boundary)).")
a["variables"]["fe_hcl_before"]["description"] = (
    "Gas HCl plus the steps of every call of the sections before b (on a mixed-route section its solid, liquid and "
    "total calls), without the clip.")
# the couplings: FormElec reads fe_a_in / fe_g_in; FormElecS / FormElecL
cs = [c for c in doc["coupling"] if not (c.get("type") == "variable_map" and (
    c.get("to", "").startswith(("FormElecS.", "FormElecL.")) or c.get("from", "").startswith(("FormElecS.", "FormElecL.")) or
    c.get("to") in ("Aerosol.aer_s_in", "Aerosol.flux_s_sub", "Aerosol.fe_tot_in")))]
for c in cs:
    if c.get("type") == "variable_map" and c.get("to") == "FormElec.a_in":
        c["from"] = "Aerosol.fe_a_in"
    if c.get("type") == "variable_map" and c.get("to") == "FormElec.g_in":
        c["from"] = "Aerosol.fe_g_in"
vm = lambda f, t, d=None: {"type": "variable_map", "from": f, "to": t, "transform": "param_to_var", **({"description": d} if d else {})}
cs += [
    vm("GasParticle.aer_s", "Aerosol.aer_s_in", "the solid ions: the solid phase at a sub-step's start"),
    vm("Rates.flux_s_capped", "Aerosol.flux_s_sub", "the solid flux over the sub-step"),
    vm("GasParticle.conform_in", "Aerosol.fe_tot_in", "the totals, sp order"),
    vm("Aerosol.fes_a_in", "FormElecS.a_in", "form_electrolytes(jsolid) on the solid phase"),
    vm("Aerosol.fe_gas_in", "FormElecS.g_in"),
    vm("Aerosol.fes_jp", "FormElecS.form_jp"),
    vm("FormElecS.a", "Aerosol.fes_a"),
    vm("FormElecS.g", "Aerosol.fes_g"),
    vm("FormElecS.elec", "Aerosol.fes_elec"),
    vm("Aerosol.fel_a_in", "FormElecL.a_in", "form_electrolytes(jliquid) on the liquid phase"),
    vm("Aerosol.fes_g", "FormElecL.g_in"),
    vm("Aerosol.fel_jp", "FormElecL.form_jp"),
    vm("FormElecL.a", "Aerosol.fel_a"),
    vm("FormElecL.g", "Aerosol.fel_g"),
] + [vm(f"{mod}.{q}", f"Aerosol.{pre}_{q}") for pre, mod in (("fes", "FormElecS"), ("fel", "FormElecL"))
     for q in ("poor", "cl_def", "dg_hno3", "dg_hcl", "dg_nh3")]
DEL = [("Aerosol.phase_mix_sub", "Mesa.reform", "the mixed-route sections, whose MESA start is the re-formed solid"),
       ("Aerosol.elec_s_reformed", "Mesa.e_salt_reformed", "the solid salts form_electrolytes(jsolid) re-formed")]
cs = [c for c in cs if c.get("to") not in ("Mesa.reform", "Mesa.e_salt_reformed")]
if "Mesa" in doc["models"]:
    cs += [vm(f, t, d) for f, t, d in DEL]
doc["coupling"] = cs
save(p, doc, fmt)
print("ok", D)
