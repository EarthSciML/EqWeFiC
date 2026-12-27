"""Turn a case of the 59-level chemistry column into one for the columns of a grid.

  column_case.py <case> <run config> <out case> --levels 40 --chem-s 600

<case> is what validation/wrfchem-column/build_case.sh writes and <run config> the name of one of its run configs.
The copy has the grid's number of levels, a chemistry step of --chem-s seconds, and the column's base state (eta,
base geopotential, base inverse density and base pressure) as parameters, which each column's request sets, where the
case has the numbers of its one column. Arrays over the levels get a default of the new length, repeating the case's
top value; requests set them too. No equation changes. The plan of the result serves every column of the grid.
"""
import argparse
import json
import os
from pathlib import Path
import shutil

TOP = "eqatmchem_scm_aerosol.esm"
OLD = 59
BASE = {"eta_w": "lev_nodes", "phi_b": "lev_nodes", "alpha_b": "lev", "p_b": "lev"}


def resized(x, levels):
    """A default whose first axis is the old column's levels (or their interfaces), at the new length."""
    if isinstance(x, list) and len(x) in (OLD, OLD + 1):
        n = levels + len(x) - OLD
        return x[:n] + [x[-1]] * (n - len(x))
    return x


def documents(case, top):
    """The document and every one it refers to, by path within the case."""
    found, todo = {}, [top]

    def refs(x, base):
        if isinstance(x, (dict, list)):
            for v in x.values() if isinstance(x, dict) else x:
                refs(v, base)
        elif isinstance(x, str) and x.endswith(".esm") and not any(ch.isspace() for ch in x):
            f = Path(os.path.normpath(base / x))
            if (case / f).is_file():
                todo.append(f)
    while todo:
        f = todo.pop()
        if f not in found:
            found[f] = json.loads((case / f).read_text())
            refs(found[f], f.parent)
    return found


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("case", type=Path)
    p.add_argument("config")
    p.add_argument("out", type=Path)
    p.add_argument("--levels", type=int, required=True)
    p.add_argument("--chem-s", type=float, required=True)
    a = p.parse_args()
    shutil.rmtree(a.out, ignore_errors=True)
    c = a.out / "couplings"
    for f, doc in documents(a.case, Path("couplings") / TOP).items():
        meta = doc.get("metaparameters", {}).get("NLEV")
        if meta and meta["default"] == OLD:
            meta["default"] = a.levels
        for model in doc.get("models", {}).values():
            model.pop("tests", None)  # of the 59-level column
            for v in model.get("variables", {}).values():
                shape = v.get("shape") or []
                if shape and shape[0] in ("lev", "lev_nodes") and "default" in v:
                    v["default"] = resized(v["default"], a.levels)
        (a.out / f).parent.mkdir(parents=True, exist_ok=True)
        (a.out / f).write_text(json.dumps(doc, indent=1))

    lib = {"esm": "1.2.0",
           "metadata": {"name": "host_base_state_inputs", "license": "MIT",
                        "description": "WRFColumnGeometry's time-invariant base state from its coupling-target "
                                       "parameters, which the host sets for each column."},
           "expression_templates": {f"input_{n}": {"params": [], "match": {"op": f"input_{n}", "args": []},
                                                   "body": f"{n}_in"} for n in BASE}}
    (c / "tests/host_base_state_inputs.esm").write_text(json.dumps(lib, indent=1))
    top = json.loads((c / TOP).read_text())
    imports = top["models"]["Geo"]["expression_template_imports"]
    hit = [i for i in imports if i["ref"].endswith("/chem170met_base_state_inputs.esm")]
    assert len(hit) == 1, imports
    hit[0]["ref"] = "./tests/host_base_state_inputs.esm"
    (c / TOP).write_text(json.dumps(top, indent=1))

    for name, model, var in (("cbmz_column.esm", "CBMZColumn", "dt"),
                             ("mosaic_aerchemistry_column.esm", "Column", "dt_nuc")):
        doc = json.loads((c / name).read_text())
        doc["models"][model]["variables"][var]["default"] = a.chem_s
        (c / name).write_text(json.dumps(doc, indent=1))

    run = json.loads((a.case / "couplings" / a.config).read_text())
    old = run["step"]["dt"]
    run["step"]["dt"] = run["time"]["end"] = a.chem_s

    def edit(n):
        if isinstance(n, dict):
            for limit in n.get("limits", []):
                if limit.get("max") == old:  # the gas chemistry's interval, the whole step
                    limit["max"] = a.chem_s
            if "dt0" in n:                   # KPP's Hstart, 0.01 of the step
                n["dt0"] = n["dt0"] * a.chem_s / old
            for v in n.values():
                edit(v)
        elif isinstance(n, list):
            for v in n:
                edit(v)
    edit(run["schedule"])
    (c / a.config).write_text(json.dumps(run, indent=1))
    print(f"{a.out}: {a.levels} levels, chemistry step {a.chem_s:g} s")


if __name__ == "__main__":
    main()
