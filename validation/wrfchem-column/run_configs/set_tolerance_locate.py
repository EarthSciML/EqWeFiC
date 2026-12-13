#!/usr/bin/env python3
"""Set the ASTEM subcycle's relative tolerance and, optionally, locate the regime switches (tolerance-mode
configs; in place or to a new file, idempotent).

usage: set_tolerance_locate.py <in run.json> <out run.json> --reltol R [--locate] [--extra-hold NAME ...]

On a config whose `astem_substeps` has a `tolerance` (tolerance_schedule.py's output):
  --reltol R      tolerance.reltol = R (the convergence studies used 1e-4, 1e-5, 1e-6).
  --locate        every held regime flag except CBMZColumn.conv (held per step, not a switch) is also listed in
                  tolerance.locate: a step-doubling trial that crosses one of those switches is shortened to the
                  crossing (EarthSciIntegrator #214) instead of being held on one side for the whole trial. With
                  --locate, Rates.route_solid (the all-solid route, which the state now decides: EqWeFiC #75) is
                  added to the held flags unless --extra-hold says otherwise, and the four flags that decide MESA's
                  phase branch Ps.path through its inputs (PHASE_INPUTS: the salts present Ps.salt_on, the
                  sulfate-poor deliquescence table Ps.mdrh_poor, the crystallization flag Ps.crh_ok and the upper
                  hysteresis leg Ps.upper_leg) are located without being held. Ps.path's own switching functions
                  compare those inputs and jump where they switch; located, each switch is found by a continuous
                  function of its own. No leaf reads them but through Ps.path, which is held, so they need not be
                  (and cannot be) held (EarthSciIntegrator D227).
  --extra-hold N  add N to tolerance.hold (and to locate with --locate); repeatable.

The configs t_h75_<n> ("held only") and t_l75_<n> ("located") of the 2026-12-09 convergence study were made by
hand from t_newton5.run.json; this script reproduced them exactly before PHASE_INPUTS was added to the located
flags (2026-12-12):
  t_h75_6 = set_tolerance_locate.py t_newton5.run.json t_h75_6.run.json --reltol 1e-6
  t_l75_6 = set_tolerance_locate.py t_newton5.run.json t_l75_6.run.json --reltol 1e-6 --locate
No note is added to the description.
"""
import argparse
import json

ap = argparse.ArgumentParser()
ap.add_argument("src")
ap.add_argument("dst")
ap.add_argument("--reltol", type=float, required=True)
ap.add_argument("--locate", action="store_true")
ap.add_argument("--extra-hold", action="append", default=None)
a = ap.parse_args()
PHASE_INPUTS = ["Ps.salt_on", "Ps.mdrh_poor", "Ps.crh_ok", "Ps.upper_leg"]
extra = a.extra_hold if a.extra_hold is not None else (["Rates.route_solid"] if a.locate else [])
NOT_LOCATED = {"CBMZColumn.conv"}


def find(n):
    if isinstance(n, dict):
        if n.get("id") == "astem_substeps":
            return n
        for v in n.values():
            r = find(v)
            if r is not None:
                return r
    elif isinstance(n, list):
        for v in n:
            r = find(v)
            if r is not None:
                return r
    return None


d = json.load(open(a.src))
sub = find(d["schedule"])
if sub is None or "tolerance" not in sub:
    raise SystemExit(f"{a.src}: no astem_substeps subcycle with a tolerance")
tol = sub["tolerance"]
tol["reltol"] = a.reltol
hold = tol.setdefault("hold", [])
hold += [h for h in extra if h not in hold]
if a.locate:
    tol["locate"] = [h for h in hold if h not in NOT_LOCATED] + [o for o in PHASE_INPUTS if o not in hold]
else:
    tol.pop("locate", None)
json.dump(d, open(a.dst, "w"), indent=1, ensure_ascii=False)
print("ok", a.dst)
