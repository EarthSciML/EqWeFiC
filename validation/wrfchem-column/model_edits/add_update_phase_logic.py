"""WRF-Chem's own tests in ASTEM's post-sub-step phase update (EqWeFiC branch update-phase-wrf-logic, stacked on
mesa-update-restart).

usage: python3 add_update_phase_logic.py <dir>      (<dir>: an EqWeFiC checkout or a case copied from one; idempotent)

WRF-Chem decides each section's phase twice over: aerosol_phase_state (at ASTEM's entry and at the end of
ASTEM_non_volatiles) and, after every ASTEM sub-step, ASTEM_semi_volatiles' phase update (module_mosaic_therm.F,
ASTEM_semi_volatiles ~6015-6025 and ASTEM_update_phase_eqblm ~6276-6354). The two use different tests:

  aerosol_phase_state (subroutine mesa, Ps.path_phase_state here): crystallization below the CRH, the upper
    hysteresis leg from the hysteresis water (water_a_hyst > 0.5 water_up), the excess-sulfate domain, no salt,
    and the mutual deliquescence humidity, all at the bin's Kelvin water activity aH2O_a.
  the update: the hysteresis leg STORED by the last aerosol_phase_state (jhyst_leg; upper only where that call
    left the bin all liquid, and nothing in the sub-step loop moves it up), then the excess-sulfate domain,
    no salt above ptol_mol_astem, and the mutual deliquescence humidity at the AMBIENT water activity aH2O;
    no crystallization test.

And WRF-Chem keeps the phase the update decides (jaerosolstate) for the next sub-step's fluxes; the model's
phase was a function of the current state, evaluated with aerosol_phase_state's tests every time.

What it edits:
  components/aerosol/mosaic/aerosol_phase_state.esm
    path_phase_state (observed): aerosol_phase_state's branch, the former `path` equation.
    path_update (observed): the update's branch, with the update's tests; jhyst_stored (parameter) is the
      stored leg it reads.
    path_held (parameter, default 0): a branch held by a run config (its phase update), 0 for none.
    path (observed): path_held where one is held, else path_phase_state. Everything downstream (state, water,
      the Kelvin factors, MESA's gate GasParticle.mesa) follows it. With path_held = 0 nothing changes.
    path_release (observed, 0): the source a run config maps into path_held where aerosol_phase_state decides
      the phase afresh (ASTEM's entry).
  couplings/eqatmchem_scm_aerosol.esm
    Aerosol.phase_path_held, Aerosol.phase_jhyst_stored: held states (no tendency) a run config writes by maps,
      coupled into Ps.path_held and Ps.jhyst_stored.
"""
import json
import sys
from pathlib import Path

D = Path(sys.argv[1])
sys.path.insert(0, str(Path(__file__).resolve().parent))
from add_mesa_update_restart_lib import ix, op, ife, faq, load, save, set_vars, set_eqs, set_coupling  # noqa: E402

# ------------------------------------------------------------------ aerosol_phase_state.esm
p = D / "components/aerosol/mosaic/aerosol_phase_state.esm"
doc, fmt = load(p)
m = doc["models"]["MosaicAerosolPhaseState"]
V = m["variables"]
old_path_desc = V["path"]["description"].split(" PATH IN EFFECT")[0]
set_vars(m, {
    "path_held": {
        "type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
        "description": "A branch (1-6, as path) held by the run: the branch ASTEM's phase update after a sub-step decided "
                       "(path_update at that moment), which WRF-Chem keeps as jaerosolstate for the next sub-step's "
                       "fluxes and its own phase update. 0 holds none, and path is aerosol_phase_state's branch at the "
                       "current state (path_phase_state). Written through a held state of the consumer by a run "
                       "config's maps: path_update at each phase update, path_release where aerosol_phase_state "
                       "decides afresh."},
    "jhyst_stored": {
        "type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
        "description": "The hysteresis leg jhyst_leg as the last aerosol_phase_state call stored it (1 upper, 0 lower), "
                       "which ASTEM's phase update reads: aerosol_phase_state sets it to the upper leg only where it "
                       "leaves the bin all liquid, and nothing in the sub-step loop moves it up (MESA_PTC and "
                       "adjust_solid_aerosol set the lower leg; do_full_deliquescence leaves it). Written through a "
                       "held state of the consumer by a run config's map from jhyst after the last aerosol_phase_state "
                       "solve before the sub-steps."},
}, "mesa_state")
set_vars(m, {
    "path_phase_state": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"],
        "description": "aerosol_phase_state's branch at water activity ah2o_a (subroutine mesa, template mesa_path): "
                       + old_path_desc},
    "path_update": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"],
        "description": "The branch of ASTEM's phase update after a sub-step (ASTEM_semi_volatiles and "
                       "ASTEM_update_phase_eqblm, module_mosaic_therm.F): 2 on the stored upper hysteresis leg "
                       "(jhyst_stored; do_full_deliquescence, all liquid); else 6 in the excess-sulfate domain "
                       "0 < X_T < 1 (MESA_PTC); else 4 with no salt above ptol_mol_astem (all solid, "
                       "adjust_solid_aerosol); else 5 below the mutual deliquescence humidity at the AMBIENT water "
                       "activity, aw0 100 < mdrh (all solid); else 6 (MESA_PTC). Unlike aerosol_phase_state it has no "
                       "crystallization test, reads the stored leg rather than the hysteresis water, and tests the "
                       "ambient water activity aH2O rather than the bin's Kelvin one."},
    "path_release": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"],
        "description": "0 on every bin: the value a run config maps into the consumer's held branch where "
                       "aerosol_phase_state decides the phase afresh (ASTEM's entry), so path is path_phase_state "
                       "again."},
}, "path_held")
V = m["variables"]
V["path"]["description"] = (
    old_path_desc + " PATH IN EFFECT (2026-12-08): path_held where a branch is held (> 0.5), else path_phase_state. "
    "WRF-Chem keeps jaerosolstate from its last phase decision, aerosol_phase_state's before the first ASTEM sub-step "
    "and the phase update's after each one; a run config holds the update's (path_update) through path_held. With "
    "path_held = 0 this is aerosol_phase_state's branch at the current state, as before.")
for e in m["equations"]:
    if e["lhs"] == "path" and e["rhs"].get("op") == "apply_expression_template":
        e["lhs"] = "path_phase_state"
eqs_new = [
    {"lhs": "path", "rhs": ife(op(">", "path_held", 0.5), "path_held", "path_phase_state")},
    {"lhs": "path_update", "rhs": faq(["k", "b"], {"k": "lev", "b": "bin"},
        ife(op(">", ix("jhyst_stored", "k", "b"), 0.5), 2.0,
            ife(op("and", op("<", ix("x_t", "k", "b"), 1.0), op(">", ix("x_t", "k", "b"), 0.0)), 6.0,
                ife(op("==", ix("salt_code", "k", "b"), 0.0), 4.0,
                    ife(op("<", op("*", ix("aw0", "k"), 100.0), ix("mdrh", "k", "b")), 5.0, 6.0)))))},
    {"lhs": "path_release", "rhs": faq(["k", "b"], {"k": "lev", "b": "bin"}, 0.0)},
]
set_eqs(m, eqs_new, "path_phase_state")
save(p, doc, fmt)

# ------------------------------------------------------------------ eqatmchem_scm_aerosol.esm
p = D / "couplings/eqatmchem_scm_aerosol.esm"
doc, fmt = load(p)
a = doc["models"]["Aerosol"]
set_vars(a, {
    "phase_path_held": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
        "description": "HELD (no tendency): the phase branch held for the ASTEM sub-steps (Ps.path_held), 0 for none. "
                       "A WRF-Chem-rule run config writes Ps.path_update into it at each post-sub-step phase update, "
                       "as WRF-Chem keeps the update's jaerosolstate for the next sub-step, and Ps.path_release (0) at "
                       "ASTEM's entry, where aerosol_phase_state decides afresh."},
    "phase_jhyst_stored": {
        "type": "unknown", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
        "description": "HELD (no tendency): the hysteresis leg the last aerosol_phase_state call stored (Ps.jhyst_stored), "
                       "which ASTEM's phase update reads. A WRF-Chem-rule run config writes Ps.jhyst into it after the "
                       "last MESA solve before the sub-steps."},
}, "phase_solid_sub")
set_eqs(a, [
    {"lhs": {"op": "D", "args": ["phase_path_held"], "wrt": "t"}, "rhs": 0.0},
    {"lhs": {"op": "D", "args": ["phase_jhyst_stored"], "wrt": "t"}, "rhs": 0.0},
], "D:phase_solid_sub")
set_coupling(doc, [
    {"type": "variable_map", "from": "Aerosol.phase_path_held", "to": "Ps.path_held", "transform": "param_to_var",
     "description": "the phase branch held for the ASTEM sub-steps (the post-sub-step phase update's)"},
    {"type": "variable_map", "from": "Aerosol.phase_jhyst_stored", "to": "Ps.jhyst_stored", "transform": "param_to_var",
     "description": "the hysteresis leg the last aerosol_phase_state stored, read by the phase update"},
], lambda c: c.get("to") == "Aerosol.phase_jhyst")
save(p, doc, fmt)
print("ok", D)
