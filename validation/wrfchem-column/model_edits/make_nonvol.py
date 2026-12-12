"""Write components/aerosol/mosaic/astem_non_volatiles.esm (model MosaicAstemNonVolatiles).

usage: python3 make_nonvol.py <eqwefic dir>
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1]) / "components/aerosol/mosaic/astem_non_volatiles.esm"


def op(o, *a):
    return {"op": o, "args": list(a)}


def ix(*a):
    return op("index", *a)


def ife(c, a, b):
    return op("ifelse", c, a, b)


def faq(out, ranges, expr, reduce=None):
    d = {"op": "faq", "output_idx": out, "args": [], "ranges": {k: ({"from": v} if isinstance(v, str) else v) for k, v in ranges.items()}, "expr": expr}
    if reduce:
        d["reduce"] = reduce
    return d


GAS_MIN = float(np.float32(1e-14))   # 1.e-14, a default-REAL literal
KB = {"k": "lev", "b": "bin"}
KBG = {"k": "lev", "b": "bin", "g": "gas"}
KG = {"k": "lev", "g": "gas"}
# electrolytes whose presence in the totals stops ammonia co-condensation (epercent(j, jtotal) /= 0):
# NaNO3 11, NaCl 12, Ca(NO3)2 13, CaCl2 14, CaCO3 22 (MOSAIC's electrolyte order)
NO_NH3 = [11, 12, 13, 14, 22]

DESC = (
    "MOSAIC's non-volatile condensation, ASTEM_non_volatiles (WRF v4.8.0 chem/module_mosaic_therm.F :8142-8391): sulfuric acid and "
    "methanesulfonic acid condense onto every section that holds aerosol, and ammonia condenses with them to neutralize what they bring. "
    "WRF-Chem does this once per chemistry step, before the semi-volatile sub-steps of ASTEM_semi_volatiles, as its own stage: "
    "SUBROUTINE ASTEM calls aerosol_phase_state and aerosolmtc (the mass-transfer coefficients kg), then ASTEM_non_volatiles(dtchem), "
    "then ASTEM_semi_volatiles(dtchem). This component is that stage's rates; the semi-volatile gases (HNO3, HCl, NH3) are "
    "astem_rate_assembly.esm's.\n\n"
    "THE STAGE. Over the step dt WRF-Chem integrates the gas exactly with kg held: H2SO4 decays as exp(-K dt), K = sum over sections "
    "of kg, and what leaves the gas, gas (1 - exp(-K dt)), is shared among the sections holding aerosol in proportion to kg (MSA the same; "
    "each only when the gas exceeds 1e-14 nmol/m3, a default-REAL literal). Written as a rate over dt, the condensation onto section b is\n"
    "  cond_b = kg_b gas (1 - exp(-K dt))/(K dt),\n"
    "the exact mean rate of the exponential over dt, and kg_b gas itself, the instantaneous rate, at dt = 0. dt is the parameter dt_nv: "
    "0 (the default) gives the instantaneous rates (WRF-Chem's dt -> 0 limit, which its rate instrumentation records as "
    "gas kg); a run that applies the stage as WRF-Chem does binds dt_nv to the step it takes (EarthSciIntegrator run-config bind_dt), "
    "and one Forward Euler step of length dt_nv then reproduces ASTEM_non_volatiles' increment exactly.\n\n"
    "AMMONIA. ASTEM_non_volatiles then condenses ammonia onto every section with aerosol whose total electrolytes hold no NaNO3, NaCl, "
    "Ca(NO3)2, CaCl2 or CaCO3 (epercent(j, jtotal) = 0, formed at the stage's entry): the smaller of 2 dSO4 + dMSA (the ammonium that "
    "neutralizes the new acid) and the section's kg-share of the ammonia the gas could lose over dt, NH3 (1 - exp(-K_NH3 dt)). This is a "
    "property of the finite stage, not a rate: as dt -> 0 the ammonia the semi-volatile surface equilibria take up with the acid "
    "replaces it. So the ammonia co-condensation is active only when dt_nv > 0, where cond_nh4_b = min(2 cond_so4_b + cond_msa_b, "
    "kg_nh3_b NH3 (1 - exp(-K_NH3 dt))/(K_NH3 dt)); at dt_nv = 0 it is zero.\n\n"
    "NOT HERE. (a) N2O5's heterogeneous uptake, which ASTEM_non_volatiles adds when n2o5_flag > 0: n2o5_flag = n2o5_hetchem, 0 in the "
    "chem_opt = 170 column (namelist.output N2O5_HETCHEM=0), so the branch is off and is not transcribed. (b) What follows the stage "
    "in WRF-Chem when an acid condensed: conform_electrolytes(jtotal) and aerosol_phase_state on every section with aerosol "
    "(conform_electrolytes.esm and the phase-state solves, which a run applies after this stage).\n\n"
    "Reference: the ASTEM tape of the chem_opt = 170 column (fork branch earthsciml-instrumented-chem170, module_esm_mesa_tape.F): "
    "the AIN/BIN records at the stage's entry (gases, kg, totals, electrolytes) and the SVT/SVB records of the first semi-volatile "
    "sub-step, after it; the exponential form above reproduces every level of step 364 to round-off (couplings/mosaic_astem_rates.esm "
    "tests astem_nonvol_*). Units: gases and ions nmol/m3 (MOSAIC's), rates nmol/(m3 s).")

variables = {
    "gas": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "gas"], "default": 0.0,
            "description": "Coupling target: the five condensing gases of each cell (H2SO4, HNO3, HCl, NH3, MSA) at the stage's entry."},
    "kg": {"type": "parameter", "units": "1/s", "shape": ["lev", "bin", "gas"], "default": 0.0,
           "description": "Coupling target: the mass-transfer coefficient of every gas to every section (gas_particle_mass_transfer.esm, aerosolmtc), held over the stage."},
    "state": {"type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
              "description": "Coupling target: jaerosolstate of each section, 0 for no aerosol (aerosol_phase_state.esm)."},
    "elec_t": {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin", "el"], "default": 0.0,
               "description": "Coupling target: the section's total electrolytes electrolyte(:, jtotal) (conform_electrolytes.esm elec), whose NaNO3, NaCl, Ca(NO3)2, CaCl2 and CaCO3 decide whether ammonia condenses with the acids."},
    "dt_nv": {"type": "parameter", "units": "s", "default": 0.0,
              "description": "The interval the stage is applied over (ASTEM_non_volatiles' dtchem). 0 (the default): the instantaneous rates kg gas, without the ammonia co-condensation. A run that applies the stage as WRF-Chem does binds it to the step it takes (EarthSciIntegrator run-config bind_dt), so that one Forward Euler step of dt_nv reproduces the stage's exact exponential increment."},
    "gas_min": {"type": "parameter", "units": "nmol/m^3", "default": GAS_MIN,
                "description": "The 1.e-14 below which ASTEM_non_volatiles condenses no H2SO4 (or MSA), a default-REAL literal held as binary32 9.999999824516700e-15."},
    "nh4_per_so4": {"type": "parameter", "units": "1", "default": 2.0,
                    "description": "The 2. of 2 delta_so4 + delta_msa: the ammonium that neutralizes one sulfate."},
    "has_aer": {"type": "unknown", "units": "1", "shape": ["lev", "bin"],
                "description": "1 where the section holds aerosol (jaerosolstate /= no_aerosol)."},
    "kg_sum": {"type": "unknown", "units": "1/s", "shape": ["lev", "gas"],
               "description": "K: the sum over the cell's sections of kg (sumkg_h2so4, sumkg_msa, sumkg_nh3, ...)."},
    "decay_mean": {"type": "unknown", "units": "1", "shape": ["lev", "gas"],
                   "description": "(1 - exp(-K dt_nv))/(K dt_nv): the mean over the interval of exp(-K t), the fraction of the instantaneous rate the exact exponential keeps on average; 1 at K dt_nv = 0."},
    "cond_so4": {"type": "unknown", "units": "nmol/(m^3*s)", "shape": ["lev", "bin"],
                 "description": "Sulfuric acid condensing onto the section: kg gas decay_mean for a section with aerosol when the gas exceeds gas_min, else 0 (delta_so4/dt)."},
    "cond_msa": {"type": "unknown", "units": "nmol/(m^3*s)", "shape": ["lev", "bin"],
                 "description": "Methanesulfonic acid condensing onto the section, as cond_so4 (delta_msa/dt)."},
    "nh3_ok": {"type": "unknown", "units": "1", "shape": ["lev", "bin"],
               "description": "1 where ammonia may condense with the acids: a section with aerosol whose total electrolytes hold no NaNO3, NaCl, Ca(NO3)2, CaCl2 or CaCO3."},
    "nh3_max": {"type": "unknown", "units": "nmol/(m^3*s)", "shape": ["lev", "bin"],
                "description": "The section's kg-share of the ammonia the gas could lose over the interval, kg_nh3 NH3 decay_mean (delta_nh3_max/dt)."},
    "cond_nh4": {"type": "unknown", "units": "nmol/(m^3*s)", "shape": ["lev", "bin"],
                 "description": "Ammonia condensing with the acids (delta_nh4/dt): min(nh4_per_so4 cond_so4 + cond_msa, nh3_max) where nh3_ok, for dt_nv > 0; 0 at dt_nv = 0 (the semi-volatile surface equilibria take the ammonia up then)."},
    "daer": {"type": "unknown", "units": "nmol/(m^3*s)", "shape": ["lev", "bin", "gas"],
             "description": "Rate into each section of the ion each gas becomes (H2SO4 -> SO4, NH3 -> NH4, MSA -> MSA; nothing for HNO3 and HCl), into the section's total phase."},
    "dgas": {"type": "unknown", "units": "nmol/(m^3*s)", "shape": ["lev", "gas"],
             "description": "Tendency of each condensing gas: minus the sum over sections of daer."},
}

KDT = op("*", ix("kg_sum", "k", "g"), "dt_nv")
eqs = [
    {"lhs": "has_aer", "rhs": faq(["k", "b"], KB, ife(op(">", ix("state", "k", "b"), 0.0), 1.0, 0.0))},
    {"lhs": "kg_sum", "rhs": faq(["k", "g"], KG, faq([], {"b": "bin"}, ix("kg", "k", "b", "g"), reduce="+"))},
    {"lhs": "decay_mean", "rhs": faq(["k", "g"], KG, ife(op(">", KDT, 0.0), op("/", op("-", 1.0, op("exp", op("neg", KDT))), KDT), 1.0))},
]


def cond(g):
    return faq(["k", "b"], KB, op("*", ix("has_aer", "k", "b"),
                                  ife(op(">", ix("gas", "k", g), "gas_min"),
                                      op("*", ix("kg", "k", "b", g), ix("gas", "k", g), ix("decay_mean", "k", g)), 0.0)))


def none_of(js):
    e = op("==", ix("elec_t", "k", "b", js[-1]), 0.0)
    for j in reversed(js[:-1]):
        e = op("and", op("==", ix("elec_t", "k", "b", j), 0.0), e)
    return e


eqs += [
    {"lhs": "cond_so4", "rhs": cond(1)},
    {"lhs": "cond_msa", "rhs": cond(5)},
    {"lhs": "nh3_ok", "rhs": faq(["k", "b"], KB, op("*", ix("has_aer", "k", "b"), ife(none_of(NO_NH3), 1.0, 0.0)))},
    {"lhs": "nh3_max", "rhs": faq(["k", "b"], KB, op("*", ix("kg", "k", "b", 4), ix("gas", "k", 4), ix("decay_mean", "k", 4)))},
    {"lhs": "cond_nh4", "rhs": faq(["k", "b"], KB, ife(op(">", "dt_nv", 0.0),
                                                     op("*", ix("nh3_ok", "k", "b"),
                                                        op("min", op("+", op("*", "nh4_per_so4", ix("cond_so4", "k", "b")), ix("cond_msa", "k", "b")),
                                                           ix("nh3_max", "k", "b"))), 0.0))},
    {"lhs": "daer", "rhs": faq(["k", "b", "g"], KBG, ix({"op": "makearray", "args": [], "regions": [[[1, 1]], [[2, 2]], [[3, 3]], [[4, 4]], [[5, 5]]],
                                                        "values": [ix("cond_so4", "k", "b"), 0.0, 0.0, ix("cond_nh4", "k", "b"), ix("cond_msa", "k", "b")]}, "g"))},
    {"lhs": "dgas", "rhs": faq(["k", "g"], KG, op("neg", faq([], {"b": "bin"}, ix("daer", "k", "b", "g"), reduce="+")))},
]


# ---------------------------------------------------------------- hand tests (one cell, one section)
def T(tid, desc, over, exp, rel=1e-12):
    asr = []
    for var, coords, val in exp:
        asr.append({"variable": var, "coords": coords, "time": 0.0, "expected": float(val),
                    "tolerance": {"rel": rel, "abs": 0.0} if val != 0 else {"rel": 0.0, "abs": 0.0}})
    return {"id": tid, "description": desc, "parameter_overrides": over, "time_span": {"start": 0, "end": 1}, "assertions": asr}


def expected(gas, kg, state, elec, dt):
    """The stage in closed form for one section: (so4, msa, nh4) rates."""
    on = 1.0 if state > 0 else 0.0
    def dm(K):
        x = K * dt
        return (1 - math.exp(-x)) / x if x > 0 else 1.0
    so4 = on * (kg[0] * gas[0] * dm(kg[0]) if gas[0] > GAS_MIN else 0.0)
    msa = on * (kg[4] * gas[4] * dm(kg[4]) if gas[4] > GAS_MIN else 0.0)
    ok = on * (1.0 if all(elec[j - 1] == 0 for j in NO_NH3) else 0.0)
    nh4 = ok * min(2 * so4 + msa, kg[3] * gas[3] * dm(kg[3])) if dt > 0 else 0.0
    return so4, msa, nh4


def hand(tid, desc, gas, kg, state, elec, dt):
    so4, msa, nh4 = expected(gas, kg, state, elec, dt)
    over = {"gas": [gas], "kg": [[kg]], "state": [[state]], "elec_t": [[elec]], "dt_nv": dt}
    c = {"lev": 1, "bin": 1}
    exp = [("daer", dict(c, gas=1), so4), ("daer", dict(c, gas=2), 0.0), ("daer", dict(c, gas=3), 0.0),
           ("daer", dict(c, gas=4), nh4), ("daer", dict(c, gas=5), msa),
           ("dgas", {"lev": 1, "gas": 1}, -so4), ("dgas", {"lev": 1, "gas": 4}, -nh4), ("dgas", {"lev": 1, "gas": 5}, -msa)]
    return T(tid, desc + " Expected: the closed form of ASTEM_non_volatiles for one section (K = that section's kg), evaluated in real64 (make_nonvol.py), rel 1e-12.", over, exp)


E0 = [0.0] * 22
E_nacl = list(E0); E_nacl[11] = 0.3
GAS = [1.911, 232.1, 11.79, 137.9, 0.0]          # level 1 of the step-364 column (nmol/m3), MSA none
KG1 = [0.01376, 0.01182, 0.01434, 0.02210, 0.0]  # a section's kg (1/s)
tests = [
    hand("nonvol_hand_instantaneous", "dt_nv = 0: the instantaneous rates kg gas, no ammonia co-condensation.", GAS, KG1, 2.0, E0, 0.0),
    hand("nonvol_hand_step60_so4_limited", "dt_nv = 60 s: sulfuric acid by the exact exponential, ammonia 2 dSO4 (smaller than the section's share of the ammonia).", GAS, KG1, 2.0, E0, 60.0),
    hand("nonvol_hand_step60_nh3_limited", "dt_nv = 60 s with little ammonia (0.05 nmol/m3) and MSA: ammonia limited by the exponential share of the gas.",
         [1.911, 232.1, 11.79, 0.05, 0.3], KG1[:4] + [0.0118], 1.0, E0, 60.0),
    hand("nonvol_hand_step60_nacl", "dt_nv = 60 s, a section holding NaCl: the acid condenses, no ammonia with it.", GAS, KG1, 3.0, E_nacl, 60.0),
    hand("nonvol_hand_below_threshold", "dt_nv = 60 s, gas H2SO4 5e-15 nmol/m3, below the 1e-14 threshold: nothing condenses, so no ammonia.", [5e-15, 232.1, 11.79, 137.9, 0.0], KG1, 2.0, E0, 60.0),
    hand("nonvol_hand_no_aerosol", "dt_nv = 60 s, a section without aerosol (state 0): nothing.", GAS, KG1, 0.0, E0, 60.0),
]

doc = {
    "esm": "1.2.0",
    "metadata": {"name": "MosaicAstemNonVolatiles", "description": DESC,
                 "tags": ["wrf-chem", "mosaic", "astem", "aerosol", "condensation"]},
    "metaparameters": {
        "NLEV": {"type": "integer", "default": 1, "description": "Grid cells (model levels); bound by the mounting coupling."},
        "NBIN": {"type": "integer", "default": 1, "description": "MOSAIC size sections per cell (nbin_a; 8 in chem_opt = 170); bound by the mounting coupling."}},
    "index_sets": {"lev": {"kind": "interval", "size": "NLEV"}, "bin": {"kind": "interval", "size": "NBIN"},
                   "gas": {"kind": "interval", "size": 5}, "el": {"kind": "interval", "size": 22}},
    "models": {"MosaicAstemNonVolatiles": {"variables": variables, "equations": eqs, "tests": tests}},
}
OUT.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n")
print("wrote", OUT)
