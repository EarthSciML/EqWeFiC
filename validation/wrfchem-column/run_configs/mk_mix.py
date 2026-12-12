"""Split gas emissions out of column_processes and set the mixing methods.
usage: mk_mix.py <in.run.json> <out.run.json> wrf|tol [reltol]
       mk_mix.py <run.json> <out.run.json> retol [reltol]
wrf:   emissions (ForwardEuler, one step), then gas mixing and particle mixing with
       WRF-Chem's vertmx theta scheme (theta 0.75, one step).
tol:   emissions as above; gas mixing and particle mixing adaptive Rodas4 under reltol,
       with the tolerance-mode mixing settings below.
retol: an already split tolerance config (gas_mix and particle_mix leaves present): rewrite
       the two mixing nodes with the tolerance-mode mixing settings below.

Tolerance-mode mixing settings (2026-12-08):
- particle mixing uses the integrator's banded solve. Mixing couples a quantity only to the
  levels above and below, so each column's matrix is a band (half-bandwidths of one level,
  88 particle quantities per level; spec D131/D153/D191, row-equilibrated LU of D194). The
  gas mixing leaf already resolves to banded; it is written explicitly.
- particle mixing freezes Aerosol.vd_mixed, the section deposition velocity: it is held at
  its value at the start of each Rodas4 step (run-config `freeze`, D189), as WRF-Chem's
  dry_dep_driver computes ddvel once before vertmx. Unfrozen, it follows the particles'
  wet size through the whole MOSAIC thermodynamics on every right-hand side, which made
  each Rodas4 step cost ~1.5 s and kept the step at 1e-5..1e-3 s.
- absolute tolerances from the case's magnitudes (step 364 column):
  gas 1 molecule cm-3 (~4e-20 mol/mol at the surface; the same abstol the KPP gas chemistry
  uses in these configs and in WRF-Chem's KPP). Gases that matter range 1e4..4e13 molecules
  cm-3; values near 1e-3..1e-1 are biogenic tracers that are essentially zero in this case.
  Aerosol.r 1e-20 mol/mol: the same amount of matter as the gas abstol. Component mixing
  ratios that matter are 1e-13..5e-8 (median SO4 4e-11, OIN 3e-9); 4e-26..1e-25 are the
  model's floor values (CO3, Ca), which abstol 1e-30 tried to resolve to 1e-4.
  Aerosol.n 1e-2 particles per mol of air (~4e-7 cm-3, 0.4 per m3): section numbers range
  15..1.5e8 per mol (6e-4..6e3 cm-3); everything above 100 per mol is relative-controlled.
"""
import json, sys

GAS_ABSTOL = 1.0
PARTICLE_ABSTOL = {"Aerosol.n": 1e-2, "Aerosol.r": 1e-20}


def tol_nodes(pm_src, rt):
    gm = {"id": "gas_mixing", "leaf": "gas_mix", "alg": "Rodas4", "linsolve": "banded",
          "control": {"reltol": rt, "abstol": GAS_ABSTOL}}
    pm = {k: v for k, v in pm_src.items() if k not in ("alg", "dt", "theta", "control", "linsolve", "freeze")}
    pm.update({"alg": "Rodas4", "linsolve": "banded", "freeze": ["Aerosol.vd_mixed"],
               "control": {"reltol": rt, "abstol": dict(PARTICLE_ABSTOL)}})
    return gm, pm


TOL_NOTE = (" 2026-12-08: mixing in tolerance mode uses the banded solve, holds the particle deposition velocity "
            "(Aerosol.vd_mixed) at each Rodas4 step's start as WRF-Chem computes ddvel before vertmx, and absolute "
            "tolerances from the case's magnitudes (gas 1 molecule cm-3, Aerosol.r 1e-20 mol/mol, Aerosol.n 1e-2 per mol) "
            "instead of 1e-30 (scripts/mk_mix.py).")

src, dst, mode = sys.argv[1:4]
d = json.load(open(src))
seq = d["schedule"]["sequence"]
if mode == "retol":
    gi = next(n for n, x in enumerate(seq) if x.get("leaf") == "gas_mix")
    pi = next(n for n, x in enumerate(seq) if x.get("leaf") == "particle_mix")
    rt = float(sys.argv[4]) if len(sys.argv) > 4 else seq[gi]["control"]["reltol"]
    seq[gi], seq[pi] = tol_nodes(seq[pi], rt)
    if TOL_NOTE not in d["description"]:
        d["description"] += TOL_NOTE
    json.dump(d, open(dst, "w"), indent=1)
    print(json.dumps([seq[gi], seq[pi]]))
    sys.exit()
ops = d["operators"]
assert ops["column_processes"]["select"]["components"] == ["CBMZColumn", "EmissionsColumn", "DryDep"]
del ops["column_processes"]
ops["emissions"] = {"select": {"components": ["EmissionsColumn"]}}
ops["gas_mix"] = {"select": {"components": ["CBMZColumn", "DryDep"]}}
i = next(n for n, x in enumerate(seq) if x.get("leaf") == "column_processes")
j = next(n for n, x in enumerate(seq) if x.get("leaf") == "particle_mix")
assert j == i + 1
em = {"id": "emissions", "leaf": "emissions", "alg": "ForwardEuler", "dt": "step"}
if mode == "wrf":
    gm = {"id": "gas_mixing", "leaf": "gas_mix", "alg": "Theta", "theta": 0.75, "dt": "step"}
    pm = dict(seq[j]); pm.update({"alg": "Theta", "theta": 0.75, "dt": "step"})
else:
    gm, pm = tol_nodes(seq[j], float(sys.argv[4]))
seq[i:j + 1] = [em, gm, pm]
d["description"] += (" 2026-12-07 (second round): gas emissions split out of column_processes into their own step before gas mixing, "
                     "as chem_driver runs emissions_driver before dry_dep_driver's vertmx; "
                     + ("gas and particle mixing use vertmx's theta scheme (theta 0.75, one step)." if mode == "wrf"
                        else "gas and particle mixing adaptive Rodas4 under the run's tolerance." + TOL_NOTE))
json.dump(d, open(dst, "w"), indent=1)
print(json.dumps(seq[i:i + 3]))
