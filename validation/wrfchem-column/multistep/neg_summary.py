#!/usr/bin/env python3
"""Summarize negatives.json of a run directory: per-step end-state negatives, split into the aerosol state and the gases."""
import json, sys
for d in sys.argv[1:]:
    n = json.load(open(f"{d}/negatives.json"))["negatives"]
    steps = sorted(n, key=int)
    aer_steps, aer_tot, aer_min, gas_min, gas_q = 0, 0, 0.0, 0.0, set()
    for s in steps:
        e = n[s].get("end", {})
        bq = e.get("by_quantity", {})
        a = sum(v for k, v in bq.items() if k in ("SO4","NO3","Cl","CO3","NH4","Na","Ca","OIN","OC","BC","number"))
        g = {k for k in bq if k not in ("SO4","NO3","Cl","CO3","NH4","Na","Ca","OIN","OC","BC","number")}
        gas_q |= g
        if a: aer_steps += 1; aer_tot += a
        if e.get("where","").startswith("gas"): gas_min = min(gas_min, e.get("min",0))
        elif a: aer_min = min(aer_min, e.get("min",0))
    st = [n[s] for s in steps if n[s].get("count", 0)]
    smin = min((x["min"] for x in st), default=0.0)
    print(f"{d}: start negatives (WRF's other-process increment added to our end) in {len(st)} steps, {sum(x['count'] for x in st)} entries, most negative {smin:.1e}")
    print(f"{d}: {len(steps)} steps; aerosol negatives at the end in {aer_steps} steps ({aer_tot} entries, most negative {aer_min:.2e} mol/mol); gas negatives in {sorted(gas_q)} (most negative {gas_min:.1e})")
