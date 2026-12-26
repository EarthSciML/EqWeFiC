"""Table of a reference run's time per process, from the timers of wrf-timers.patch.

  process_times.py <run directory> [<run directory>...]

Several runs of one case are combined by taking each step's shortest time per timer: they do the same work, and other
programs on the machine only add time. The first step, which reads and initializes, is left out. Time is given per
column and step, per cell and step, and per cell and simulated hour.
"""
import json
from pathlib import Path
import re
import sys

# name, timer, depth in the table; a row "less" is a timer minus the timers named
ROWS = [("whole step", "step", 0),
        ("dynamics and physics, with the species' transport", "dynamics_and_physics", 1),
        ("advection of the species", "species_advection", 2),
        ("horizontal diffusion of the species", "species_horizontal_diffusion", 2),
        ("physics but microphysics", "physics", 2),
        ("microphysics", "microphysics", 2),
        ("rest: dynamics, transport of water", ("dynamics_and_physics", "species_advection",
                                                "species_horizontal_diffusion", "physics", "microphysics"), 2),
        ("chemistry", "chemistry", 1),
        ("emissions", "emissions", 2),
        ("photolysis", "photolysis", 2),
        ("aerosol optics", "aerosol_optics", 2),
        ("vertical mixing and dry deposition", "dry_deposition_and_mixing", 2),
        ("gas chemistry", "gas_chemistry", 2),
        ("aerosol", "aerosol", 2),
        ("gas-particle transfer", "aerosol_gas_particle", 3),
        ("nucleation", "aerosol_nucleation", 3),
        ("coagulation", "aerosol_coagulation", 3),
        ("grid-scale rain scavenging", "wet_deposition", 2),
        ("rest: diagnostics, copies", ("chemistry", "emissions", "photolysis", "aerosol_optics",
                                       "dry_deposition_and_mixing", "gas_chemistry", "aerosol", "wet_deposition"), 2)]


def setting(text, name):
    return float(re.search(rf"^\s*{name}\s*=\s*([\d.]+)", text, re.M).group(1))


def main():
    runs = [Path(p) for p in sys.argv[1:]]
    nl = (runs[0] / "namelist.input").read_text()
    nx, ny, nz = (int(setting(nl, n)) - 1 for n in ("e_we", "e_sn", "e_vert"))
    dt = setting(nl, "time_step")
    logs = [[json.loads(line) for line in (r / "timers.jsonl").open()] for r in runs]
    n = len(logs[0])
    assert all(len(x) == n for x in logs)
    timers = {k for step in logs[0] for k in step} - {"step"} | {"step"}

    # "step" is both the step's number and the name of the whole step's timer; JSON keeps the last
    def mean(name):
        if isinstance(name, tuple):
            return mean(name[0]) - sum(mean(x) for x in name[1:])
        if name not in timers:
            return 0.0
        return sum(min(x[k].get(name, [0.0])[0] for x in logs) for k in range(1, n)) / (n - 1)
    cols = nx * ny
    whole = mean("step")
    print(f"{nx} x {ny} columns, {nz} layers, time step {dt:g} s, steps 2 to {n}, {len(runs)} run(s)\n")
    print("| Process | ms per column-step | us per cell-step | us per cell and simulated hour | share |")
    print("| --- | ---: | ---: | ---: | ---: |")
    for label, name, depth in ROWS:
        t = mean(name)
        if t == 0:
            continue
        print(f"| {'&nbsp;' * 4 * depth}{label} | {1e3 * t / cols:.3f} | {1e6 * t / cols / nz:.2f} | "
              f"{1e6 * t / cols / nz * 3600 / dt:.1f} | {100 * t / whole:.1f}% |")


if __name__ == "__main__":
    main()
