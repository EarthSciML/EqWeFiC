#!/usr/bin/env python3
"""Turn a WRF-Chem-rule run config's ASTEM subcycle into a step-doubling (tolerance-mode) subcycle.

usage: wrf_to_tolerance.py <in WRF-rule run.json> <out run.json> [--reltol R] [--hmax H]

The WRF-Chem-rule `astem_substeps` subcycle takes its sub-step from ASTEM_calculate_dtmax (`limits`: the
named expression `astem_dtmax`). In tolerance mode the sub-step is chosen by the integrator's step-doubling
error control (EarthSciIntegrator D196 `tolerance`), with only a plain upper bound kept:
  - `limits` becomes [{"max": H}] (default 100 s, the ceiling ASTEM_calculate_dtmax also applies);
  - `tolerance` becomes {"reltol": R} (default 1e-4).
It also keeps the tolerance mode's gas chemistry on KPP_Rodas3, the method its cases were made and measured with:
the seed config, which this mode starts from, carries the WRF-Chem-rule mode's method, KPP_Ros3 since 2026-12-19
(set_gaschem_kpp.py). Nothing else changes. Follow it with set_astem_abstol.py (per-state absolute tolerances),
set_tolerance_mode.py (ROS2 leaf, regime flags held over each trial) and tolerance_schedule.py (no WRF-Chem phase
bookkeeping, MESA by semismooth Newton). The note those scripts append to the description says what changed, so this
one adds none.

This step was done by hand when the tolerance cases of 2026-12-08 were made (r6_tol.run.json from
mx_w_upd.run.json); the script reproduces that config exactly.
"""
import argparse
import json

ap = argparse.ArgumentParser()
ap.add_argument("src")
ap.add_argument("dst")
ap.add_argument("--reltol", type=float, default=1e-4)
ap.add_argument("--hmax", type=float, default=100)
a = ap.parse_args()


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
if sub is None:
    raise SystemExit(f"{a.src}: no astem_substeps subcycle")
hmax = int(a.hmax) if float(a.hmax).is_integer() else a.hmax
sub["limits"] = [{"max": hmax}]
gas = [n for n in d["schedule"]["sequence"] if n.get("leaf") == "gaschem"]
if len(gas) != 1:
    raise SystemExit(f"{a.src}: {len(gas)} gaschem leaves at the top of the schedule, not one")
gas[0]["alg"] = "KPP_Rodas3"
sub.setdefault("tolerance", {})["reltol"] = a.reltol
json.dump(d, open(a.dst, "w"), indent=1, ensure_ascii=False)
print("ok", a.dst)
