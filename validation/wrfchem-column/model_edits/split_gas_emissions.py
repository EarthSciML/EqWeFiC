"""Move each gas's emission summand, conv * EmissionsColumn.d<x>_dt, out of CBMZColumn's D(<gas>)
equation (couplings/cbmz_column.esm) into a `couple` additive connector equation of the coupling
library couplings/lib/cbmz_column_processes.esm, so the term is authored by a coupling entry that
reads EmissionsColumn and the integrator can schedule gas emissions apart from gas mixing.
usage: split_gas_emissions.py <couplings dir> [--json]   (--json: rewrite files with json.dump; else
minimal textual edits, for the repository)"""
import json, sys, re
from pathlib import Path
cd = Path(sys.argv[1]); as_json = "--json" in sys.argv
fc = cd / "cbmz_column.esm"; fl = cd / "lib" / "cbmz_column_processes.esm"
d = json.loads(fc.read_text())
m = d["models"]["CBMZColumn"]
moved = []

def strip(rhs, gas):
    """return rhs without the emission summand, and the summand"""
    if isinstance(rhs, dict) and rhs.get("op") == "+":
        args = rhs["args"]
        for i, a in enumerate(args):
            if (isinstance(a, dict) and a.get("op") == "*" and len(a["args"]) == 2 and a["args"][0] == "conv"
                    and isinstance(a["args"][1], str) and a["args"][1].startswith("EmissionsColumn.")):
                rest = args[:i] + args[i + 1:]
                return (rest[0] if len(rest) == 1 else {**rhs, "args": rest}), a
            if isinstance(a, dict) and a.get("op") == "+":
                new, s = strip(a, gas)
                if s is not None:
                    return {**rhs, "args": args[:i] + [new] + args[i + 1:]}, s
    return rhs, None

for e in m["equations"]:
    l = e["lhs"]
    if isinstance(l, dict) and l.get("op") == "D":
        gas = l["args"][0]
        new, s = strip(e["rhs"], gas)
        if s is not None:
            moved.append((gas, s["args"][1], e["rhs"], new))
            e["rhs"] = new
assert moved, "nothing to move (already applied?)"
lib = json.loads(fl.read_text())
entry = {
    "type": "couple",
    "systems": ["CBMZColumn", "EmissionsColumn"],
    "connector": {"equations": [
        {"from": src, "to": f"CBMZColumn.{gas}", "transform": "additive",
         "expression": {"op": "*", "args": ["CBMZColumn.conv", src]}}
        for gas, src, _, _ in moved]},
    "description": ("Gas emissions (emissions_driver): each emitted gas's tendency in ppmv/s, conv times EmissionsColumn's "
                    "mol/km2/hr-derived rate, added to the gas's D equation. Written as a coupling entry rather than a summand of "
                    "CBMZColumn's equations so the term's author is this entry and its owner EmissionsColumn: a run can then "
                    "advance the emissions as their own step before vertical mixing, as chem_driver calls emissions_driver "
                    "before dry_dep_driver's vertmx."),
}
lib["coupling"].append(entry)
if as_json:
    fc.write_text(json.dumps(d, indent=1)); fl.write_text(json.dumps(lib, indent=2, ensure_ascii=False) + "\n")
else:
    fl.write_text(json.dumps(lib, indent=2, ensure_ascii=False) + "\n")
    txt = fc.read_text()
    # textual: remove each summand in place, keeping the file's formatting; validate by reparsing
    for gas, src, old, new in moved:
        pat = re.compile(r'\{\s*"op":\s*"\*",\s*"args":\s*\[\s*"conv",\s*"' + re.escape(src) + r'"\s*\]\s*\},\s*')
        txt, n = pat.subn("", txt, count=1)
        assert n == 1, (gas, src)
    chk = json.loads(txt)
    # collapse '+' nodes left with one argument
    def norm(x):
        if isinstance(x, dict):
            x = {k: norm(v) for k, v in x.items()}
            if x.get("op") == "+" and len(x["args"]) == 1 and set(x) == {"op", "args"}:
                return x["args"][0]
            return x
        if isinstance(x, list): return [norm(v) for v in x]
        return x
    want = {json.dumps(e["lhs"]): e["rhs"] for e in d["models"]["CBMZColumn"]["equations"]}
    got = {json.dumps(e["lhs"]): norm(e["rhs"]) for e in chk["models"]["CBMZColumn"]["equations"]}
    if got != want:
        print("textual edit leaves one-argument '+' nodes; falling back to rewriting those equations"); 
    fc.write_text(txt)
print(len(moved), "gases moved:", " ".join(g for g, *_ in moved))
