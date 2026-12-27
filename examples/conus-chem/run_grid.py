"""One run over all columns of the grid, from column_forcing.py's files, beside WRF-Chem's end states.

  run_grid.py <files dir> <case> <plan> <out dir> --steps 6,33 [--chunk 8] -- <run_plan command>

Each of --steps starts from WRF-Chem's states and runs the plan's interval, for a plan made from lift_case.py's run
config. Prints the time per column and step, the runner's memory, and per species group the difference from WRF-Chem's
end state (compare_columns.py's measure: root mean square over a column, relative to the value's own): the median,
the 99th percentile and the largest over all columns. differences.npz holds every column's, and
end_<step>.npz every state at the end of the step, each column's values in one row in the order of a run of one column.
--chunk is how many columns the runner takes through the step at a time: more need more memory and change no result.
The memory is sampled while a step runs: its usual size, and the most, which includes writing the end states, all
columns in one JSON file.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import threading
import time

import netCDF4 as nc
import numpy as np

COMPONENTS = ("SO4", "NO3", "Cl", "CO3", "NH4", "Na", "Ca", "OIN", "OC", "BC")
GASES = ("O3", "NO", "NO2", "HNO3", "NH3", "SO2", "H2SO4", "HCl", "HCHO", "PAN", "OH", "HO2", "H2O2", "CO")


def opened(path):
    d = nc.Dataset(path)
    d.set_auto_mask(False)
    return d


def difference(ours, theirs):
    """Per column (first axis) over everything else."""
    rms = lambda x: np.sqrt(np.mean(np.square(x.reshape(len(x), -1)), axis=1))  # noqa: E731
    return rms(ours - theirs) / np.maximum(rms(theirs), 1e-300)


class Memory(threading.Thread):
    """A process's resident memory, sampled every half second."""

    def __init__(self, pid):
        super().__init__(daemon=True)
        self.pid, self.gb, self.stop = pid, [], threading.Event()

    def run(self):
        while not self.stop.wait(0.5):
            self.gb.append(int(next(x.split()[1] for x in open(f"/proc/{self.pid}/status") if x.startswith("VmRSS"))) / 1e6)

    def end(self):
        self.stop.set()
        self.join()
        return self.gb or [float("nan")]


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for n in ("files", "case", "plan", "out"):
        p.add_argument(n, type=Path)
    p.add_argument("--steps", type=lambda s: [int(x) for x in s.split(",")], required=True)
    p.add_argument("--chunk", type=int, default=8)
    p.add_argument("command", nargs="+")
    a = p.parse_args()
    out, files = a.out.resolve(), a.files.resolve()
    out.mkdir(parents=True, exist_ok=True)
    forcing, start, end = (opened(files / f"{n}.nc") for n in ("forcing", "start", "end"))
    first = int(forcing.first_step)
    names = [n for n in forcing.variables if n != "step"]
    stepped = [n for n in names if "step" in forcing[n].dimensions]
    states = [n for n in start.variables if n != "step"]
    arrays = [n for n in names if set(forcing[n].dimensions) & {"lev", "lev_nodes"}]
    ny, nx = (len(forcing.dimensions[d]) for d in ("south_north", "west_east"))
    span = json.loads((a.plan / "plan.json").read_text())["time"]
    n_steps = round((span["end"] - span["start"]) / float(forcing.step_s))
    command = [*a.command, "--chunk", str(a.chunk), "--serve", "--array-parameters", ",".join(arrays),
               str(a.plan.resolve())]
    log = open(out / "serve.log", "w")
    s = subprocess.Popen(command, cwd=a.case / "couplings", stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log,
                         text=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
    table = {}
    for step in a.steps:
        r = step - first
        request = {"files": {"record": "step", "axes": ["west_east", "south_north"], "start": [
            {"path": str(files / "start.nc"), "names": states, "first": r},
            {"path": str(files / "forcing.nc"), "names": names, "first": r}],
            "steps": {"path": str(files / "forcing.nc"), "names": stepped, "first": r}}, "json": str(out / f"end_{step}.json")}
        memory = Memory(s.pid)
        memory.start()
        t0 = time.perf_counter()
        s.stdin.write(json.dumps(request) + "\n")
        s.stdin.flush()
        line = s.stdout.readline()
        if not line:
            raise SystemExit(f"step {step}: the runner ended with {s.wait()}; see {out / 'serve.log'}")
        answer = json.loads(line)
        wall = time.perf_counter() - t0
        gb = memory.end()
        cells = nx * ny * n_steps
        print(f"step {step}: {answer}; {1e3 * answer.get('seconds', wall) / cells:.1f} ms per column and step "
              f"({1e3 * wall / cells:.1f} with reading and writing), {np.median(gb):.2f} GB while it runs, {max(gb):.2f} GB at most", flush=True)
        if not answer.get("ok"):
            continue
        ours = json.loads((out / f"end_{step}.json").read_text())["states"]

        def pair(name):
            theirs = end[name][r + n_steps - 1].reshape((ny * nx, -1))
            return np.asarray(ours[name][-1]).reshape((ny * nx, -1), order="F"), theirs
        got = {g: difference(*pair(f"CBMZColumn.{g}")) for g in GASES}
        nlev = len(forcing.dimensions["lev"])
        mine, theirs = pair("Aerosol.r")
        mine = mine.reshape((ny * nx, nlev, 8, 10), order="F")
        theirs = theirs.reshape((ny * nx, nlev, 8, 10))
        got.update({n: difference(mine[..., c], theirs[..., c]) for c, n in enumerate(COMPONENTS)})
        mine, theirs = pair("Aerosol.n")
        got["number"] = difference(mine.reshape((ny * nx, nlev, 8), order="F"), theirs.reshape((ny * nx, nlev, 8)))
        table[step] = got
        np.savez(out / f"end_{step}.npz", **{n: np.asarray(v[-1]).reshape((ny * nx, -1), order="F") for n, v in ours.items()})
        (out / f"end_{step}.json").unlink()
    s.stdin.close()
    s.wait()
    if not table:
        raise SystemExit("no step ran")
    print("\n| Quantity | median | 99th percentile | largest | at step, column (west_east, south_north) |\n| --- | ---: | ---: | ---: | --- |")
    for q in next(iter(table.values())):
        x = np.stack([t[q] for t in table.values()])
        k, c = np.unravel_index(np.nanargmax(x), x.shape)
        bad = "" if np.isfinite(x).all() else f" ({(~np.isfinite(x)).sum()} not finite)"
        print(f"| {q} | {np.median(x):.1e} | {np.percentile(x, 99):.1e} | {x.max():.1e}{bad} | {list(table)[k]}, ({c % nx}, {c // nx}) |")
    np.savez(out / "differences.npz", **{f"{s}|{q}": v for s, t in table.items() for q, v in t.items()})


if __name__ == "__main__":
    main()
