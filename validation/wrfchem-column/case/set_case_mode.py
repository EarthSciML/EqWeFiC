#!/usr/bin/env python3
"""Set a MOSAIC column case's mode in its coupled document (idempotent).

usage: set_case_mode.py <case dir> wrf-chem|tolerance

A run config cannot set a model parameter, so the model switches that differ between the two modes are couplings
of the case's couplings/eqatmchem_scm_aerosol.esm, written here (make_aerosol_case.py --mode calls this): a switch of
the coupled document's own Aerosol model takes the mode's value as its default; a switch of a mounted component is
bound by a variable_map entry to an Aerosol parameter mode_<switch> holding the value. The components stay as
the repository has them.

  switch                               wrf-chem   tolerance
  Rates.skip_evaporating_liquid        1          0          ASTEM_flux_wet's signed equilibrium test (FORTRAN_BUGS
                                                             B31): stop all exchange of a liquid section from which
                                                             every gas would evaporate
  Aerosol.substep_phase_held           1          0          the maps after an ASTEM sub-step read the phase held
                                                             from the sub-step's start (the run config writes it with
                                                             phase_jsolid), not the state's
  Aerosol.mtc_per_call                 1          0          ASTEM's mass-transfer coefficients from the wet diameter
                                                             at the ASTEM call's entry (the run config writes it with
                                                             the map mtc_hold, run_configs/add_mtc_hold.py; EqWeFiC
                                                             #82), not the state's
  CBMZRateConstants.peroxy_per_call    1          0          CBM-Z's peroxy-dependent rate coefficients from the
                                                             peroxy radicals at the gas-chemistry call's entry (the
                                                             run config writes them with the map peroxy_hold,
                                                             run_configs/add_peroxy_hold.py), not the current ones

  Mesa.g (where the case mounts MESA)  GasParticle.mesa_rate  GasParticle.mesa_rate_cp   MOSAIC's rate for its relaxation,
                                                             or the complementarity residual for a converged solve

  MESA's shared-ion limits             not mounted  mounted   MesaIon (couplings/mosaic_mesa_shared_ion.esm: the
                                                             multipliers of the limits n_i >= 0 on each liquid
                                                             species) and I2EFloor, ZsrFloor, ActFloor (g_cp's
                                                             activities at the floored liquid), wired by
                                                             couplings/lib/mosaic_mesa_shared_ion.esm

  Mesa, MESA's unknown                 mosaic_mesa_  mosaic_mesa_  the solid amounts, in which mesa_ptc steps, or
                                       equilibrium   salt_fraction their fractions of the most the section can form
                                                                   (Mesa.x_salt, coupled to Eq.x_salt): a converged solve
                                                                   takes derivatives, which in amounts overflow where a
                                                                   species' total vanishes

  <M>.xt_poor (every mounted component  each component's     2 (Aerosol.mode_xt_poor)   the sulfate ratio X_T at and
  that has it: Ps, Conform, FormElec*,  default, MOSAIC's    in every component        above which a section is
  I2E, Act, Eq, Tiny, Liq, Sol, Mix)    literal (no coupling)                          sulfate-poor (X_T >= xt_poor)

MOSAIC decides "sulfate-poor" with different literals: form_electrolytes, ions_to_electrolytes and ASTEM's surface
cases at X_T >= 1.9999 (binary32), compute_activities at X_T > 2, mesa and mesa_estimate_eleliquid at X_T >= 2. In the
band between them the regime flags disagree. The tolerance mode tests X_T >= 2 everywhere: 2 is the stoichiometric
point at which the cations (NH4 + Na + 2 Ca) exactly neutralise the sulfate as M2SO4, the point where each sulfate-rich
branch (letovicite, bisulfate) and each sulfate-poor branch (nitrate and chloride salts) both reduce to the neutral
sulfate, and below it conform_electrolytes' sulfate-poor branch would discard the unneutralised sulfate (FORTRAN_BUGS
B33).

A switch the case's model does not have is skipped (a case built from an older checkout).

In the WRF-Chem-rule mode, a switch of the coupled document's own Aerosol model is also folded into the equations
of that model that read it: the switch takes the mode's value there, and a selection (ifelse) whose condition is
then a constant is replaced by the branch it selects. A case runs in one mode, so this changes no value, only what
each derived document of the plan evaluates. Unfolded, a selection on a switch keeps both branches in every document
that reads it (a selection evaluates both branches), and in this mode the branch not taken is the whole phase-state
chain (the electrolytes, MESA's phase decision and the activity coefficients with their MTEM tables) behind
phase_route_mix, phase_route_solid, r_solid_start and dp_wet, which the maps hysw_store, form_electrolytes and
mesa_restart and the non-volatile stage's held inputs then evaluated for nothing. The switch stays a parameter with
the mode's value as its default (the coupled document's own inline tests set it).
The tolerance mode is not folded. There the branches not taken are held states (phase_mix_sub, phase_solid_sub,
r_solid, dp_wet_call), which cost little, and dropping them from the ASTEM leaf's readings removes dp_wet_call from
the leaf's block, which changes its error norm and so its sub-steps (the end state of step 200 moved by up to
7.6e-6 relative); folding dr_solid to 0 would leave r_solid advanced by no node.
"""
import json
import sys
from pathlib import Path

MODES = {"wrf-chem": 1.0, "tolerance": 0.0}
SHARED_ION_MOUNTS = ("I2EFloor", "ZsrFloor", "ActFloor", "MesaIon")
SHARED_ION_LIB = "lib/mosaic_mesa_shared_ion.esm"
SALT_FRACTION = "./mosaic_mesa_salt_fraction.esm"
XT_POOR_TOLERANCE = 2.0
SWITCHES = [
    ("skip_evaporating_liquid", "Rates", "skip_evaporating_liquid",
     "ASTEM_flux_wet's signed equilibrium test (FORTRAN_BUGS B31): 1 stops all exchange of a liquid section from which "
     "every gas would evaporate, as WRF-Chem does; 0 evaporates it."),
    ("substep_phase_held", "Aerosol", "substep_phase_held",
     "1: the maps after an ASTEM sub-step read the phase held from the sub-step's start (WRF-Chem's bookkeeping, "
     "written by the run config's phase_jsolid map); 0: the phase at the current state."),
    ("mtc_per_call", "Aerosol", "mtc_per_call",
     "1: ASTEM's mass-transfer coefficients from the wet diameter at the ASTEM call's entry (Aerosol.dp_wet_call, "
     "written by the run config's mtc_hold map), as WRF-Chem calls aerosolmtc once per ASTEM call; 0: from the "
     "state's wet diameter."),
    ("peroxy_per_call", "CBMZRateConstants", "peroxy_per_call",
     "1: CBM-Z's ten peroxy-dependent rate coefficients from the peroxy radicals at the gas-chemistry call's entry "
     "(CBMZColumn.<X>_call, written by the run config's peroxy_hold map), as WRF-Chem's KPP interface calls "
     "Update_RCONST once per chemistry step; 0: from the current concentrations."),
]


COMPARE = {">": lambda a, b: a > b, "<": lambda a, b: a < b, ">=": lambda a, b: a >= b, "<=": lambda a, b: a <= b,
           "==": lambda a, b: a == b, "!=": lambda a, b: a != b}


def is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def fold(e, values):
    """e with each switch named in values replaced by its value, and each comparison of constants and each
    selection on a constant condition evaluated. Nothing else is rewritten."""
    if isinstance(e, str):
        return values.get(e, e)
    if isinstance(e, list):
        return [fold(x, values) for x in e]
    if not isinstance(e, dict):
        return e
    e = {k: (fold(v, values) if k in ("args", "expr") else v) for k, v in e.items()}
    op, args = e.get("op"), e.get("args")
    if op in COMPARE and len(args) == 2 and all(is_num(a) for a in args):
        return 1.0 if COMPARE[op](*args) else 0.0
    if op == "ifelse" and is_num(args[0]):
        return args[1] if args[0] != 0 else args[2]
    return e


def fold_switches(model, values):
    """Fold the switches into every equation of model whose right-hand side names one; the names folded."""
    folded = []
    for eq in model.get("equations", []):
        rhs = fold(eq["rhs"], values)
        if rhs != eq["rhs"]:
            eq["rhs"] = rhs
            folded.append(eq["lhs"] if isinstance(eq["lhs"], str) else json.dumps(eq["lhs"]))
    return folded


def has_var(case, top, model, var):
    ent = top["models"].get(model)
    if ent is None:
        return False
    if "ref" in ent:
        f = (case / "couplings" / ent["ref"]).resolve()
        d = json.loads(f.read_text())
        m = d["models"][ent["model"]] if "model" in ent else next(iter(d["models"].values()))
    else:
        m = ent
    return var in m.get("variables", {})


def main():
    case, mode = Path(sys.argv[1]), sys.argv[2]
    if mode not in MODES:
        raise SystemExit(f"mode {mode!r}: wrf-chem or tolerance")
    val = MODES[mode]
    p = case / "couplings/eqatmchem_scm_aerosol.esm"
    doc = json.loads(p.read_text())
    present = [s for s in SWITCHES if has_var(case, doc, s[1], s[2])]
    # The values live as parameters of the coupled document's own Aerosol model (inlined into its readers, so no
    # operator advances it), bound into each switch by variable_map entries.
    doc["models"].pop("CaseMode", None)
    aer = doc["models"]["Aerosol"]["variables"]
    targets = {f"{m}.{v}" for _, m, v, _ in present}
    doc["coupling"] = [c for c in doc["coupling"] if c.get("to") not in targets]
    own = {}
    for name, m, v, desc in present:
        if m == "Aerosol":
            aer[v]["default"] = val
            own[v] = val
            continue
        aer[f"mode_{name}"] = {"type": "parameter", "units": "1", "default": val,
                               "description": f"{mode} mode (set_case_mode.py). " + desc}
        doc["coupling"].append({"type": "variable_map", "from": f"Aerosol.mode_{name}", "to": f"{m}.{v}",
                                "transform": "param_to_var", "description": f"the {mode} mode's value"})
    # The coupled document's own switches folded into the Aerosol equations that read them (see the top)
    folded = fold_switches(doc["models"]["Aerosol"], own) if mode == "wrf-chem" else []
    # MESA's residual: MOSAIC's rate for its relaxation (wrf-chem), the complementarity residual for a converged
    # semismooth Newton solve (tolerance), where the case mounts MESA's unknown and the column has it
    if "Mesa" in doc["models"] and has_var(case, doc, "GasParticle", "mesa_rate_cp"):
        src = "GasParticle.mesa_rate" if mode == "wrf-chem" else "GasParticle.mesa_rate_cp"
        for c in doc["coupling"]:
            if c.get("to") == "Mesa.g":
                c["from"] = src
                c["description"] = ("MOSAIC's MESA rates S - 1 on the bins mesa_ptc decides, for its relaxation"
                                    if mode == "wrf-chem" else
                                    "MESA's complementarity residual (ln S at the floored liquid less the shared-ion "
                                    "multipliers; -x_salt where MESA does not decide), for the semismooth Newton "
                                    "solve")
    # MESA's unknown in the tolerance mode: the solid salts as fractions of the most the section can form. That document
    # takes fewer inputs than the relaxation's (no scale, no restart of the phase update).
    mesa = doc["models"].get("Mesa")
    if mesa is not None and mode == "wrf-chem" and mesa["ref"] == SALT_FRACTION:
        raise SystemExit(f"{p}: a tolerance-mode case; build the wrf-chem case anew")
    if mesa is not None and mode == "tolerance" and has_var(case, doc, "Eq", "x_salt"):
        mesa["ref"] = SALT_FRACTION
        doc["coupling"] = [c for c in doc["coupling"] if c.get("to") != "Eq.x_salt"
                           and (not c.get("to", "").startswith("Mesa.")
                                or has_var(case, doc, "Mesa", c["to"].removeprefix("Mesa.")))]
        doc["coupling"].append({"type": "variable_map", "from": "Mesa.x_salt", "to": "Eq.x_salt",
                                "transform": "param_to_var",
                                "description": "the solid salts as fractions of the most the section can form, in which "
                                               "the converged solve's residual g_cp is written"})
    # MESA's shared-ion limits (tolerance mode only): the multipliers (MesaIon) and the second liquid-thermodynamics
    # chain that evaluates g_cp's activities at the floored liquid, wired by couplings/lib/mosaic_mesa_shared_ion.esm
    for name in SHARED_ION_MOUNTS:
        doc["models"].pop(name, None)
    doc["coupling"] = [c for c in doc["coupling"]
                       if not (c.get("type") == "coupling_import" and c.get("ref") == SHARED_ION_LIB)]
    if (mode == "tolerance" and "Mesa" in doc["models"] and has_var(case, doc, "Eq", "ion_mult")
            and (case / "couplings" / SHARED_ION_LIB).exists()):
        for name, like in (("I2EFloor", "I2E"), ("ZsrFloor", "Zsr"), ("ActFloor", "Act")):
            doc["models"][name] = {k: v for k, v in doc["models"][like].items()}
        doc["models"]["MesaIon"] = {"ref": "./mosaic_mesa_shared_ion.esm", "model": "MesaIon",
                                    "bindings": dict(doc["models"]["Mesa"].get("bindings", {}))}
        doc["coupling"].append({
            "type": "coupling_import", "ref": SHARED_ION_LIB,
            "bind": {"Column": "GasParticle", "Lg": "Lg", "Const": "Const", "Eq": "Eq", "Ion": "MesaIon",
                     "I2EFloor": "I2EFloor", "ZsrFloor": "ZsrFloor", "ActFloor": "ActFloor"},
            "description": "tolerance mode (set_case_mode.py): MESA's shared-ion limits, the multipliers MesaIon and "
                           "g_cp's activities at the floored liquid (I2EFloor, ZsrFloor, ActFloor)"})
    # The sulfate-poor threshold: one value in every component in the tolerance mode, each component's own MOSAIC
    # literal (its default) in the WRF-Chem-rule mode
    xt_mounts = [m for m in doc["models"] if m != "Aerosol" and has_var(case, doc, m, "xt_poor")]
    doc["coupling"] = [c for c in doc["coupling"] if c.get("from") != "Aerosol.mode_xt_poor"]
    aer.pop("mode_xt_poor", None)
    if mode == "tolerance" and xt_mounts:
        aer["mode_xt_poor"] = {"type": "parameter", "units": "1", "default": XT_POOR_TOLERANCE,
                               "description": "tolerance mode (set_case_mode.py). The sulfate ratio X_T at and above "
                               "which every MOSAIC component calls a section sulfate-poor: 2, where the cations "
                               "exactly neutralise the sulfate (MOSAIC's own tests use 1.9999, > 2 and >= 2)."}
        for m in xt_mounts:
            doc["coupling"].append({"type": "variable_map", "from": "Aerosol.mode_xt_poor", "to": f"{m}.xt_poor",
                                    "transform": "param_to_var",
                                    "description": "the tolerance mode's sulfate-poor threshold"})
    p.write_text(json.dumps(doc, indent=1))
    print(case, mode, {f"{m}.{v}": val for _, m, v, _ in present},
          {f"{m}.xt_poor": (XT_POOR_TOLERANCE if mode == "tolerance" else "default") for m in xt_mounts},
          "folded into Aerosol." + ", ".join(folded))


main()
