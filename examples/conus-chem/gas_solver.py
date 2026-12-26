"""WRF-Chem's gas solver by itself on every level of the sample: its steps, its time per level and its results.

  gas_solver.py <sample.json> <run dir> <WRF source, built> <out dir> [--repeat 20] [--profiles <run_sample.py's out dir>]

Links gas_solver.f90 with the solver's object files of the WRF-Chem build (so it needs the compiler that built them)
and calls it on the inputs that the recorder kept for each level (dumps/esm_dump_cbmz_kpp_*). Afterwards
<out dir>/gas_solver < <out dir>/levels.txt runs without WRF. The rate constants are among the inputs, so the time
does not include computing them. --profiles prints EqWeFiC's counts for the same columns beside KPP's.
"""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

OBJECTS = ("Integr", "Jacobian", "JacobianSP", "Parameters", "Precision")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for n in ("sample", "run", "wrf", "out"):
        p.add_argument(n, type=Path)
    p.add_argument("--repeat", type=int, default=20)
    p.add_argument("--profiles", type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    sample = json.loads(a.sample.read_text())
    lines = []
    for c in sample["columns"]:
        call = (c["step"] - 1) * sample["tiles"] + c["tile"]
        x = {k: np.ravel(v["data"]) for k, v in
             json.loads((a.run / f"dumps/esm_dump_cbmz_kpp_{call}.json").read_text())["vars"].items()}
        nlev = len(x["temp"])
        for k in range(nlev):
            level = [x["time_start"].tolist() + x["time_end"].tolist(), x["icntrl"], x["rcntrl"], x["atol"], x["rtol"]]
            level += [x[n].reshape(nlev, -1)[k] for n in ("var_in", "fix", "rconst", "var_out")]
            lines += [" ".join(repr(v.item() if hasattr(v, "item") else v) for v in row) for row in level]
    count = len(lines) // 9
    (a.out / "levels.txt").write_text(f"{count} {a.repeat}\n" + "\n".join(lines) + "\n")
    chem = a.wrf / "chem"
    subprocess.run(["gfortran", "-O2", "-J", str(a.out), f"-I{chem}", str(Path(__file__).with_name("gas_solver.f90")),
                    *(str(chem / f"module_kpp_cbmz_mosaic_{o}.o") for o in OBJECTS), "-o", str(a.out / "gas_solver")], check=True)
    text = subprocess.run([str(a.out / "gas_solver")], stdin=(a.out / "levels.txt").open(), check=True, text=True,
                          stdout=subprocess.PIPE).stdout
    (a.out / "counts.txt").write_text(text)
    r = np.array([line.split() for line in text.splitlines()], dtype=float)
    assert len(r) == count and (r[:, 8] == 1).all(), "the solver failed on a level"
    kpp = {"accepted": r[:, 3], "rejected": r[:, 2] - r[:, 3], "Jacobians": r[:, 1], "factorizations": r[:, 5],
           "right-hand sides": r[:, 0]}
    ours = {}
    if a.profiles:
        n = []
        for c in sample["columns"]:
            q = json.loads((a.profiles / f"profile_{c['name']}.json").read_text())
            leaf = next(v for v in q["leaves"] if "/gaschem_levels/" in v["path"])
            rhs = next(d for d in q["documents"] if (d["document"], d["at"]) == ("gaschem.rhs", "cells"))
            n.append([leaf["steps"], leaf["rejected"], leaf["jacobians"], leaf["factorizations"], rhs["served"]])
        ours = dict(zip(kpp, np.sum(n, axis=0) / count))
    print(f"{count} levels; largest relative difference from WRF-Chem's recorded result {r[:, 10].max():.1e}\n")
    print("| Mean per level | WRF-Chem | EqWeFiC |\n| --- | ---: | ---: |")
    for k, v in kpp.items():
        print(f"| {k} | {v.mean():.1f} | " + (f"{ours[k]:.1f} |" if ours else "|"))
    print(f"| microseconds (KPP's integrator only) | {r[:, 9].mean():.1f} | |")


if __name__ == "__main__":
    main()
