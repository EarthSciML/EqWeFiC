"""Tables of what the sample's columns cost (run_sample.py, with --profile), beside WRF-Chem's time per process.

  sample_table.py <sample.json> <run_sample.py's out dir> [--wrf <run directory with timers.jsonl>]

By kind of column: instructions and seconds per column and step, the gas-particle sub-steps per level, and the
equilibrium's section iterations (the sections still iterating, summed over the passes of its solves). By process:
our time beside WRF-Chem's. "Weighted" is the mean over the columns the sample was drawn from, each column counting
for its share of its class.
"""
import argparse
import json
from pathlib import Path

import numpy as np

# our schedule's nodes under the root, by the process of WRF-Chem's timers they do the work of
NODES = {"emissions": "emissions", "gas_mixing": "dry_deposition_and_mixing", "root.3": "dry_deposition_and_mixing",
         "mix_floor_in": "dry_deposition_and_mixing", "mix_floor_out": "dry_deposition_and_mixing",
         "peroxy_hold": "gas_chemistry", "gaschem_levels": "gas_chemistry", "conform_entry": "aerosol_gas_particle",
         "astem_call": "aerosol_gas_particle", "hysw_store": "aerosol_gas_particle",
         "section_moving": "aerosol_gas_particle", "root.11": "nucleation and coagulation"}
NAMES = {"emissions": "emissions", "dry_deposition_and_mixing": "vertical mixing, dry deposition, rain scavenging",
         "gas_chemistry": "gas chemistry", "aerosol_gas_particle": "gas-particle transfer, with section moving",
         "nucleation and coagulation": "nucleation and coagulation"}


def profile(path):
    r = json.loads(path.read_text())
    levels = next(s["groups"] for s in r["subcycles"] if s["path"].endswith("astem_substeps"))
    return {"substeps": sum(s["substeps"] for s in r["subcycles"] if s["path"].endswith("astem_substeps")) / levels,
            "sections": sum(s["blocks_iterated"] for s in r["solves"]),
            "gas steps": sum(x["steps"] for x in r["leaves"] if "/gaschem_levels/" in x["path"])}


def shares(out):
    """Each process's share of the time, over all columns and without what the runner does on first use only."""
    first, both = (json.loads((out / f"profile_{n}.json").read_text()) for n in ("first", "all"))
    t = {}
    for r, sign in ((both, 1), (first, -1)):
        for n in r["nodes"]:
            if n["path"].count("/") == 1:
                p = NODES.get(n["path"].split("/")[1], n["path"].split("/")[1])
                t[p] = t.get(p, 0.0) + sign * n["seconds"]
    total = both["run"]["seconds"] - first["run"]["seconds"]
    return {p: x / total for p, x in t.items()}


def wrf_times(run):
    import process_times
    rows = [json.loads(line) for line in (run / "timers.jsonl").open()][1:]
    nl = (run / "namelist.input").read_text()
    cols = np.prod([process_times.setting(nl, n) - 1 for n in ("e_we", "e_sn")])
    return {k: 1e3 * np.mean([r.get(k, [0.0])[0] for r in rows]) / cols
            for k in set().union(*rows) - {"step"}}


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("sample", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--wrf", type=Path)
    a = p.parse_args()
    sample = {c["name"]: c for c in json.loads(a.sample.read_text())["columns"]}
    costs = json.loads((a.out / "costs.json").read_text())
    rows = []
    for k, name in enumerate(costs["columns"]):
        runs = [r[k] for r in costs["rounds"]]
        if not all(r["ok"] for r in runs):
            print(f"FAILED {name}: {runs[0].get('error')}")
            continue
        c = sample[name]
        rows.append({**c, "s": min(r["seconds"] for r in runs), "g": min(r["instructions"] for r in runs) / 1e9,
                     **profile(a.out / f"profile_{name}.json")})
    for r in rows:
        r["w"] = r["class_share"] / sum(q["class"] == r["class"] for q in rows)
    print(f"{costs['processor']}, one thread, {len(rows)} columns\n")
    kinds = [("all, weighted", lambda r: True)] + [(w, lambda r, w=w: w in r["class"].split()) for w in
                                                   ("land", "sea", "day", "night", "clear", "cloud", "clean", "polluted")]
    print("| Columns | number | 10^9 instructions: least | mean | most | s: mean | most | sub-steps per level | "
          "section iterations | gas steps per level |\n| --- |" + " ---: |" * 9)
    nlev = 40
    for label, keep in kinds:
        q = [r for r in rows if keep(r)]
        if not q:
            continue
        w = np.array([r["w"] for r in q])
        m = lambda f: float((w * [f(r) for r in q]).sum() / w.sum())  # noqa: E731, B023
        print(f"| {label} | {len(q)} | {min(r['g'] for r in q):.2f} | {m(lambda r: r['g']):.2f} | {max(r['g'] for r in q):.2f} | "
              f"{m(lambda r: r['s']):.2f} | {max(r['s'] for r in q):.2f} | {m(lambda r: r['substeps']):.1f} | "
              f"{m(lambda r: r['sections']):.0f} | {m(lambda r: r['gas steps']) / nlev:.1f} |")
    g = np.array([r["g"] for r in rows])
    print("\nCorrelation of a column's instructions with: " + ", ".join(
        f"{n} {np.corrcoef(g, [f(r) for r in rows])[0, 1]:+.2f}" for n, f in (
            ("section iterations", lambda r: r["sections"]), ("gas steps", lambda r: r["gas steps"]),
            ("cosine of the solar zenith angle", lambda r: r["coszen"]), ("log NOx", lambda r: np.log(r["nox_ppb"])),
            ("levels over 40 % humidity", lambda r: r["levels_rh_above_40"]), ("2 m temperature", lambda r: r["t2_k"]))))
    w = np.array([r["w"] for r in rows]) / sum(r["w"] for r in rows)
    total = 1e3 * sum(x * r["s"] for x, r in zip(w, rows))
    ours = {p: total * x for p, x in shares(a.out).items()}
    wrf = wrf_times(a.wrf) if a.wrf else {}
    if wrf:
        wrf["dry_deposition_and_mixing"] += wrf["wet_deposition"]
        wrf["nucleation and coagulation"] = wrf["aerosol_nucleation"] + wrf["aerosol_coagulation"]
    print("\n| ms per column and step | EqWeFiC | WRF-Chem | ratio |\n| --- | ---: | ---: | ---: |")
    for q in sorted(ours, key=lambda q: -ours[q]):
        x = wrf.get(q)
        print(f"| {NAMES.get(q, q)} | {ours[q]:.1f} | " + (f"{x:.3f} | {ours[q] / x:.0f} |" if x else "| |"))
    same = sum(wrf.get(q, 0.0) for q in ours)
    print(f"| these processes together (ours: the whole column step) | {total:.1f} | " + (f"{same:.3f} | {total / same:.0f} |" if same else "| |"))
    if wrf:
        print(f"\nWRF-Chem's photolysis ({wrf['photolysis']:.3f} ms) and aerosol optics ({wrf['aerosol_optics']:.3f} ms) have no "
              "counterpart: the columns are given WRF-Chem's photolysis rates.")


if __name__ == "__main__":
    main()
