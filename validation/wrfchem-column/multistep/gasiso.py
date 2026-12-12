#!/usr/bin/env python3
"""The gas-chemistry leaf by itself, from WRF-Chem's KPP input of each step (isolation study).

  gasiso.py <plan dir> <K0> <N> <outdir>

For step K the plan's defaults get the step's forcing (stepdata.step_forcing: photolysis frequencies, column
geometry, temperature and moisture) and the 66 CBM-Z species of WRF-Chem's KPP entry (cbmz_kpp dump var_in,
molec/cm3, O1D and O3P included); run_plan runs the plan over the 60 s step, and the end state of the 66 species,
in KPP's species order, is written to <outdir>/iso_<K>.npy for kppcmp.py to compare with WRF-Chem's var_out.
"""
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import msrun  # noqa: E402
import stepdata as sd  # noqa: E402
from kppcmp import KIDX  # noqa: E402


def edit_plan(plan, out, vals):
    plan, out = Path(plan), Path(out)
    if out.exists():
        shutil.rmtree(out)
    (out / "derived").mkdir(parents=True)
    shutil.copy(plan / "plan.json", out / "plan.json")
    seen = set()
    for f in sorted((plan / "derived").iterdir()):
        d = json.loads(f.read_text())
        for mn, m in d.get("models", {}).items():
            for vn, v in m.get("variables", {}).items():
                key = f"{mn}.{vn}"
                if key in vals and "default" in v:
                    v["default"] = vals[key]
                    seen.add(key)
        (out / "derived" / f.name).write_text(json.dumps(d))
    need = {k for k in vals if k.startswith("CBMZColumn.")}
    assert need <= seen, sorted(need - seen)
    return seen


def main():
    plan, K0, N, outdir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4])
    outdir.mkdir(parents=True, exist_ok=True)
    for K in range(K0, K0 + N):
        if (outdir / f"iso_{K}.npy").exists():
            continue
        vals = sd.step_forcing(K)
        vi = np.asarray(sd.dump("cbmz_kpp", K)["var_in"], float)
        for s, i in KIDX.items():
            vals[f"CBMZColumn.{s}"] = vi[i].tolist()
        pdir = outdir / f"plan_{K}"
        seen = edit_plan(plan, pdir, vals)
        oj = outdir / f"out_{K}.json"
        t = time.time()
        msrun.run_step(pdir, oj, outdir / f"log_{K}.txt")
        dt = time.time() - t
        st = json.load(open(oj))["states"]
        y = np.zeros_like(vi)
        for s, i in KIDX.items():
            a = np.asarray(st[f"CBMZColumn.{s}"])
            assert np.array_equal(a[0], vi[i]), (K, s)
            y[i] = a[-1]
        np.save(outdir / f"iso_{K}.npy", y)
        shutil.rmtree(pdir)
        os.remove(oj)
        print(f"step {K}: {dt:.1f} s ({len(seen)} defaults set)", flush=True)


if __name__ == "__main__":
    main()
