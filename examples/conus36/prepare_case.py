"""Write the runnable EqWeFiC case of the CONUS 36 km S5 coupling from this example's WRF files.

The coupling (couplings/eqweather_real_cu_conus36.esm) reads four WRF files through its data-source mounts: In reads
real.exe's wrfinput_d01 and wrfbdy_d01, GwdIn the orography statistics in wrfinput_d01, and RadIn and LandIn the land
surface and radiation fields of WRF's first history frame (the state after WRF's own physics initialization). This
script points those mounts at the given files and then writes the case with tools/real_run_case.py, which copies the
documents the coupling mounts, takes the host geometry from wrfinput_d01, and sets the run's end and output directory.
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

REPO = Path(__file__).resolve().parents[2]
MODEL = "eqweather_real_cu_conus36"


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("wrfinput", type=Path)
    p.add_argument("wrfbdy", type=Path)
    p.add_argument("wrfout0", type=Path, help="WRF's history file of the initial time (one frame)")
    p.add_argument("case", type=Path)
    p.add_argument("--out", type=Path, required=True, help="directory for the run's Zarr output")
    p.add_argument("--end", type=float, required=True, help="run end (s)")
    args = p.parse_args()
    files = {"wrfinput": args.wrfinput, "wrfbdy": args.wrfbdy, "wrfsfc": args.wrfout0, "wrfland": args.wrfout0}
    files = {k: str(v.resolve(strict=True)) for k, v in files.items()}

    # real_run_case.py takes the repository as the coupling's grandparent directory. Give it a copy of the
    # repository's couplings directory, holding links to everything but the coupling, whose data paths are replaced.
    src = args.case.with_name(args.case.name + ".src")
    shutil.rmtree(src, ignore_errors=True)
    (src / "couplings").mkdir(parents=True)
    for name in ("components", "lib"):
        os.symlink(REPO / name, src / name)
    for entry in (REPO / "couplings").iterdir():
        if entry.name != MODEL + ".esm":
            os.symlink(entry, src / "couplings" / entry.name)
    doc = json.loads((REPO / "couplings" / (MODEL + ".esm")).read_text())
    for model in doc["models"].values():
        subs = model.get("url_substitutions", {})
        for key in subs:
            subs[key] = files[key]
    (src / "couplings" / (MODEL + ".esm")).write_text(json.dumps(doc, indent=1))

    subprocess.run([sys.executable, REPO / "tools" / "real_run_case.py", src / "couplings" / (MODEL + ".esm"),
                    REPO / "couplings" / (MODEL + ".run.json"), args.case, "--out", args.out.resolve(),
                    "--end", str(args.end)], check=True)
    shutil.rmtree(src)


if __name__ == "__main__":
    main()
