#!/usr/bin/env python3
"""Case-only, WRF-Chem-rule cases only: vertical mixing of the stored aerosol water and the stored hysteresis water.

usage: add_water_mixing.py <case>   (idempotent; after add_water_transfer_diag.py and add_hysw_carry_diag.py)

WRF-Chem (chem_opt = 170, CASE DEFAULT of dry_dep_driver's mix_select) runs vertmx on every chem species nv = 2 ..
num_chem, so each section's water_a0b (waterptr_aer) and hysw_a0b (hyswptr_aer) are mixed with the same ekmfull,
dryrho_1d, zzfull and zz as the other particle quantities, and mosaic_drydep_driver hands vertmx the section's
deposition velocity for both (ddvel(l1) = vdep_aer for ll = -1, water, and ll = 0, the hysteresis water), capped as
the other particle quantities are. The result is written back for kts .. kte-1 only. The next MOSAIC call reads the
mixed hysteresis water (water_a_hyst = rsub(hyswptr) conv2a) to choose each section's hysteresis leg; the mixed
water is overwritten by ASTEM at every level, so it reaches no end state (dry deposition reads it before vertmx).

Here neither was mixed: Aerosol.water_out and Aerosol.hysw_out (the case's stored water and stored hysteresis
water) were carried only by section moving and coagulation, and ASTEM read the parameter Aerosol.hysw (the
step's start value). Edits (case copy only, couplings/eqatmchem_scm_aerosol.esm):
  NMIXEDP 88 -> 104: ParticleMix's species axis gains the stored water of the eight sections (columns 89-96) and the
      stored hysteresis water (97-104), packed into Aerosol.mixing_ratio as the components are (x hp.factgas), each
      with its section's capped deposition velocity in Aerosol.vd_mixed;
  Aerosol.dwater_mix, Aerosol.dhysw_mix: those columns of dC_mix unpacked (zero in the top layer, as dr_mix), added to
      D(water_out) and D(hysw_out);
  Aerosol.water_hyst (what ASTEM's phase state reads) = hysw_out conv2a instead of hysw conv2a, so ASTEM reads the
      mixed hysteresis water. The driver must start hysw_out from the step's hysteresis water (msrun.py does whenever
      the case has Aerosol.hysw_out: the carried value with MSRUN_CARRY_HYSW=1, else WRF-Chem's start value).
The tolerance-mode configs keep a case without this edit: there the water is formed from the state.
dry_dep_driver's floor max(epsilc, chem) is not applied, as for the other particle quantities.
"""
import json
import sys
from pathlib import Path

C = Path(sys.argv[1]) / "couplings"
p = C / "eqatmchem_scm_aerosol.esm"
d = json.load(open(p))
a = d["models"]["Aerosol"]
V = a["variables"]
assert "hysw_out" in V and "water_out" in V, "needs add_water_transfer_diag.py and add_hysw_carry_diag.py"
if "dwater_mix" in V:
    print("already applied", p); sys.exit()
NB = d["metaparameters"]["NBIN"]["default"]
NC = d["metaparameters"]["NCOMP"]["default"]
n0 = NC * NB + NB
mp = d["metaparameters"]["NMIXEDP"]
assert mp["default"] == n0, mp
mp["default"] = n0 + 2 * NB
mp["description"] = (
    "Particle quantities vertmx mixes here: the NCOMP component mixing ratios and the number mixing ratio of each of "
    "the NBIN sections (88), then CASE ONLY the stored water (Aerosol.water_out) and the stored hysteresis water "
    "(Aerosol.hysw_out) of each section (16), 104.")
ix = lambda *x: {"op": "index", "args": list(x)}
faq2 = lambda e: {"op": "faq", "output_idx": ["k", "b"], "args": [],
                  "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}}, "expr": e}
eqs = {e["lhs"]: e for e in a["equations"] if isinstance(e["lhs"], str)}
mr = eqs["mixing_ratio"]["rhs"]
assert len(mr["regions"]) == NC + 1
for j, v in enumerate(["water_out", "hysw_out"]):
    lo = n0 + j * NB + 1
    mr["regions"].append([[1, "NLEV"], [lo, lo + NB - 1]])
    mr["values"].append(faq2({"op": "*", "args": [ix(v, "k", "b"), "hp.factgas"]}))
vd = eqs["vd_mixed"]["rhs"]
assert len(vd["regions"]) == NC + 1
for j in range(2):
    lo = n0 + j * NB + 1
    vd["regions"].append([[lo, lo + NB - 1]])
    vd["values"].append(json.loads(json.dumps(vd["values"][0])))
wh = eqs["water_hyst"]["rhs"]["expr"]["args"][0]
assert wh == ix("hysw", "k", "b"), wh
eqs["water_hyst"]["rhs"]["expr"]["args"][0] = ix("hysw_out", "k", "b")
V["water_hyst"]["description"] = ("water_a_hyst = rsub(hyswptr) conv2a (map_mosaic_species). CASE ONLY: from the "
                                  "stored hysteresis water Aerosol.hysw_out, after vertmx mixed it.")
for v, off, what in (("dwater_mix", n0, "stored water"), ("dhysw_mix", n0 + NB, "stored hysteresis water")):
    V[v] = {"type": "unknown", "units": "1/s", "shape": ["lev", "bin"],
            "description": f"CASE ONLY: vertical mixing of the {what} (vertmx on water_a0b / hysw_a0b with the "
                           "section's deposition velocity): ParticleMix.dC_dt unpacked, zero in the top layer as dr_mix."}
    a["equations"].append({"lhs": v, "rhs": faq2({"op": "ifelse", "args": [
        {"op": ">=", "args": ["k", "NLEV"]}, 0.0,
        {"op": "/", "args": [ix("dC_mix", "k", {"op": "+", "args": [off, "b"]}), "hp.factgas"]}]})})
n = 0
for e in a["equations"]:
    l = e["lhs"]
    if isinstance(l, dict) and l.get("op") == "D" and l["args"][0] in ("water_out", "hysw_out"):
        add = "dwater_mix" if l["args"][0] == "water_out" else "dhysw_mix"
        assert e["rhs"]["op"] == "+", e
        e["rhs"]["args"].append(add)
        n += 1
assert n == 2, n
note = (" ROUND 9 (2026-12-10, case only, WRF-Chem-rule): the stored water and the stored hysteresis water are mixed "
        "by vertmx with the other particle quantities (ParticleMix columns 89-104), and ASTEM reads the mixed "
        "hysteresis water (Aerosol.water_hyst from hysw_out); scripts/add_water_mixing.py.")
d["metadata"]["description"] = d["metadata"].get("description", "") + note
json.dump(d, open(p, "w"), indent=1)
print("ok", p)
