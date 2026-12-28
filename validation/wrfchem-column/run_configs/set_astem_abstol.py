#!/usr/bin/env python3
"""Realistic absolute tolerances for the ASTEM subcycle's step-doubling `tolerance` (tolerance-mode configs).

usage: set_astem_abstol.py <run config> [...]   (in place, idempotent)

The subcycle's `tolerance` defaulted abstol to 1e-6 for every state, so only the gases (molecules cm-3,
values ~1e8-1e11) set the error; particle masses (mol/mol, ~1e-12) never did. Same magnitudes as the
tolerance-mode mixing (mk_mix.py) for the gases (1 molecule cm-3) and for Aerosol.n (1e-2 per mol). Aerosol.r has
1e-17 mol/mol: at the mixing's 1e-20 the steps 200-204 of the column take 2.8 times the instructions, for a change
of the end states of at most 2.0e-5 of each variable's largest value.
reltol is kept.
"""
import json
import sys

GASES = ["H2SO4", "HNO3", "HCl", "NH3", "N2O5", "SO2"]
ABSTOL = {"Aerosol.r": 1e-17, "Aerosol.n": 1e-2, **{f"CBMZColumn.{g}": 1.0 for g in GASES}}
NOTE = (" 2026-12-08: the ASTEM subcycle's step-doubling tolerance has per-state abstols (gases 1 molecule cm-3, "
        "Aerosol.r 1e-17 mol/mol, Aerosol.n 1e-2 per mol) instead of the default 1e-6 for every state.")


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


for p in sys.argv[1:]:
    d = json.load(open(p))
    sub = find(d["schedule"])
    if sub is None or "tolerance" not in sub:
        raise SystemExit(f"{p}: no astem_substeps subcycle with a tolerance")
    sub["tolerance"]["abstol"] = dict(ABSTOL)
    if NOTE not in d.get("description", ""):
        d["description"] = d.get("description", "") + NOTE
    json.dump(d, open(p, "w"), indent=1, ensure_ascii=False)
    print("ok", p)
