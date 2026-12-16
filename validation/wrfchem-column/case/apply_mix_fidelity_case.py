#!/usr/bin/env python3
"""WRF-Chem-rule mixing fidelity for a multi-step comparison case (case-only; 2026-12-10).

  apply_mix_fidelity_case.py <case dir> <in run config> <out run config>

1. apply_mix_fidelity.py's EqWeFiC edits on the case's couplings (conform's carbonate written back; dry_dep_driver's
   epsilc floor as the map sources Aerosol.r_mixfloor, n_mixfloor and CBMZColumn.<G>_mixfloor, and the top-level
   floor of the mixing inputs behind mix_floor).
2. The case-only stored water and hysteresis water (add_water_mixing.py) get the same floor: water_out_mixfloor and
   hysw_out_mixfloor (epsilc / (factaernum ug_per_g mw_water_aer), below the top), and the top level of their
   mixing input floored when mix_floor = 1.
3. Aerosol.mix_floor and CBMZColumn.mix_floor default to 1 in the case (a WRF-Chem-rule case).
4. Run config: operator mix_floor (a map of Aerosol.r, n, water_out, hysw_out and the 64 mixed gases to their floored
   values), applied before gas mixing (pblst = max(epsilc, chem)) and after particle mixing (chem = max(epsilc,
   pblst)); the particle mixing leaf freezes Aerosol.vd_mixed, as dry_dep_driver computes ddvel once before vertmx
   (run_configs/set_tolerance_mode.py freezes it in the tolerance-mode configs too).
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "model_edits"))
import apply_mix_fidelity as amf  # noqa: E402

case, rc_in, rc_out = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
cd = case / "couplings"
amf.main(["x", str(cd)])

pa = cd / "eqatmchem_scm_aerosol.esm"
d = json.load(open(pa))
a = d["models"]["Aerosol"]
V = a["variables"]
EPS_W = amf.op("/", "epsilc_mass", amf.op("*", amf.op("*", "hp.factaernum", "hp.ug_per_g"), "hp.mw_water_aer"))
if "water_out_mixfloor" not in V:
    vals = amf.eqn(a, "mixing_ratio")["rhs"]["values"]
    assert len(vals) == 13, "run add_water_mixing.py first"
    for i, q in ((11, "water_out"), (12, "hysw_out")):
        old = amf.ix(q, "k", "b")
        assert json.dumps(old) in json.dumps(vals[i]), (i, q)
        vals[i] = amf.replace(vals[i], old, amf.top_floor(old, EPS_W))
        V[f"{q}_mixfloor"] = {"type": "unknown", "units": "mol/mol", "shape": ["lev", "bin"],
                              "description": f"case-only: {q} with dry_dep_driver's epsilc floor below the top"}
        a["equations"].append({"lhs": f"{q}_mixfloor", "rhs": amf.faq(["k", "b"], [("k", "lev"), ("b", "bin")], amf.op(
            "ifelse", amf.op(">=", "k", "NLEV"), amf.ix(q, "k", "b"), amf.op("max", EPS_W, amf.ix(q, "k", "b"))))})
V["mix_floor"]["default"] = 1.0
d["metadata"]["description"] += (" CASE (2026-12-10, apply_mix_fidelity_case.py): mix_floor = 1; the stored water "
                                 "and hysteresis water get the epsilc floor too (water_out_mixfloor, hysw_out_mixfloor).")
pa.write_text(json.dumps(d, indent=2) + "\n")

pc = cd / "cbmz_column.esm"
d = json.load(open(pc))
m = d["models"]["CBMZColumn"]
m["variables"]["mix_floor"]["default"] = 1.0
gases = [k[:-len("_mixfloor")] for k in m["variables"] if k.endswith("_mixfloor")]
pc.write_text(json.dumps(d, indent=2) + "\n")

rc = json.load(open(cd / rc_in))
mp = {"Aerosol.r": "Aerosol.r_mixfloor", "Aerosol.n": "Aerosol.n_mixfloor",
      "Aerosol.water_out": "Aerosol.water_out_mixfloor", "Aerosol.hysw_out": "Aerosol.hysw_out_mixfloor"}
mp.update({f"CBMZColumn.{g}": f"CBMZColumn.{g}_mixfloor" for g in gases})
rc["operators"]["mix_floor"] = {"map": mp}
seq = rc["schedule"]["sequence"]
ids = [n.get("id", n.get("leaf")) for n in seq]
if "mix_floor_in" not in ids:
    i = ids.index("gas_mixing")
    seq.insert(i, {"id": "mix_floor_in", "map": "mix_floor"})
    j = next(k for k, n in enumerate(seq) if n.get("leaf") == "particle_mix")
    seq.insert(j + 1, {"id": "mix_floor_out", "map": "mix_floor"})
pm = next(n for n in seq if n.get("leaf") == "particle_mix")
pm["freeze"] = ["Aerosol.vd_mixed"]
rc["description"] += (" 2026-12-10 (apply_mix_fidelity_case.py): dry_dep_driver's epsilc floor as the map mix_floor "
                      "before gas mixing and after particle mixing (and the top level of the mixing inputs, "
                      "mix_floor = 1); the particle deposition velocity Aerosol.vd_mixed frozen over the mixing step; "
                      "conform's carbonate written back.")
(cd / rc_out).write_text(json.dumps(rc, indent=1) + "\n")
print("wrote", cd / rc_out, "with", len(mp), "floored quantities;", [n.get("id", n.get("leaf")) for n in seq[:6]])
