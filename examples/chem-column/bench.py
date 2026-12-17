#!/usr/bin/env python3
"""Benchmark of the chem column on one thread: WRF-Chem's own cost against the runners of EqWeFiC's column.

    bench.py requests <case> <out.jsonl> <step>...
        Write a `run_plan --serve` request for each step (as msrun.py's reset runs make them): the step's forcing
        and WRF-Chem's state at its start. MSRUN_CARRY_WATER and MSRUN_CARRY_HYSW are read as msrun.py reads them.
    bench.py wrf <wrf.exe> <WRF-Chem run directory> <out dir> [--exec "<command prefix>"] [--repeat <n>]
        Run wrf.exe without its JSON dumps, as it is and with each of gas chemistry, aerosol chemistry and
        vertical mixing switched off, each in a copy of the run directory's inputs under <out dir>, the four runs
        <n> times over, and write <out dir>/wrf.json: time per step of each run (each step's shortest time over
        the <n>, averaged over the steps after the first 10) and time per column and step of each process.
    bench.py serve <label> <mode> <plan> <requests.jsonl> <out dir> [--repo <name>=<checkout>]... -- <command>...
        Start <command> --serve <plan> (a runner that speaks `run_plan --serve`), send it the requests one at a
        time, and write <out dir>/result.json: load time and each step's time (the runner's own figures), and the
        end state of each step, out_<step>.json. Run it in the case's couplings directory.
    bench.py julia-env <env dir> <Project.toml> <Manifest.toml> <name>=<package directory>...
        Write a Julia environment whose path packages are the given directories (the example's registered
        packages otherwise).
    bench.py table <wrf dir> <out stem> <result dir>...
        Print the table and write it to <out stem>.txt, with everything in it to <out stem>.json.
    bench.py compare <old bench.json> <new bench.json>
        Times of two benchmark runs side by side, and each runner's end states (same bits, or the largest
        relative difference).

Times per step are WRF's own timing lines and the runners' own `run` times (the run of the plan and the writing of
its end state; the evaluation of the initial state is reported apart). The first step of a runner includes
whatever it compiles or warms up on first use; "later steps" is the mean of the steps after the first.
"""
import argparse
import datetime
import json
import os
import platform
import re
import shlex
import socket
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent

# WRF-Chem: the runs, each with one namelist switch set to 0 (None: as built), and the process each difference is.
WRF_RUNS = [
    ("as built", None),
    ("gas chemistry off", "gaschem_onoff"),
    ("aerosol off", "aerchem_onoff"),
    ("vertical mixing off", "vertmix_onoff"),
]
WRF_PROCESSES = [
    ("gas chemistry", "gas chemistry off"),
    ("aerosol", "aerosol off"),
    ("vertical mixing with dry deposition", "vertical mixing off"),
]
# What wrf.exe reads from the run directory (its namelist is written from the run directory's).
WRF_INPUTS = ["GENPARM.TBL", "LANDUSE.TBL", "RRTM_DATA", "SOILPARM.TBL", "VEGPARM.TBL", "force_ideal.nc",
              "input_soil", "input_sounding", "wrfchemi_00z_d01", "wrfchemi_12z_d01", "wrfinput_d01"]
# Steps excluded from WRF-Chem's mean: the first step reads and initializes, and the next few warm up.
WRF_SKIP = 10
# Environment variables that set thread counts, recorded with every result.
THREAD_VARS = ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "RAYON_NUM_THREADS",
               "JULIA_NUM_THREADS"]


def machine():
    cpu = platform.processor() or platform.machine()
    try:
        for line in open("/proc/cpuinfo"):
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    return {"host": socket.gethostname(), "cpu": cpu,
            "date": datetime.datetime.now().astimezone().isoformat(timespec="seconds")}


def checkout(path):
    """The commit of a checkout and how many files differ from it (git status --porcelain, untracked included)."""
    def git(*a):
        # no optional locks: git status does not refresh the index, so nothing is written into the checkout
        r = subprocess.run(["git", "--no-optional-locks", "-C", str(path), *a], capture_output=True, text=True)
        return r.stdout.strip() if r.returncode == 0 else None
    return {"path": str(Path(path).resolve()), "commit": git("rev-parse", "HEAD"),
            "changed_files": len((git("status", "--porcelain") or "").splitlines())}


# ---------------------------------------------------------------- requests

def requests(args):
    sys.path.insert(0, str(HERE.parents[1] / "validation" / "wrfchem-column" / "multistep"))
    import msrun
    import stepdata as sd
    mw = msrun.case_mw(args.case)
    hysw_out = msrun.CARRY_HYSW or msrun.case_has_hysw_out(args.case)
    tmp = "%s.%d.tmp" % (args.out, os.getpid())
    with open(tmp, "w") as f:
        for k in args.steps:
            vals = msrun.start_values(k, sd.wrf_state(k, "start", mw), mw, hysw_out)
            f.write(json.dumps({"step": k, "values": vals}) + "\n")
    os.replace(tmp, args.out)


# ---------------------------------------------------------------- WRF-Chem

def namelist_set(text, key, value):
    new, n = re.subn(r"(?m)^(\s*%s\s*=\s*)[^\n]*$" % re.escape(key), r"\g<1>%s," % value, text)
    if n != 1:
        raise SystemExit("namelist: %s appears %d times" % (key, n))
    return new


def namelist_int(text, key):
    m = re.search(r"(?m)^\s*%s\s*=\s*(\d+)" % re.escape(key), text)
    if not m:
        raise SystemExit("namelist: no %s" % key)
    return int(m.group(1))


def wrf(args):
    exe, rundir, out = Path(args.wrf_exe).resolve(), Path(args.run_dir), Path(args.out)
    prefix = shlex.split(args.exec or "")
    out.mkdir(parents=True, exist_ok=True)
    base = (rundir / "namelist.input").read_text()
    columns = (namelist_int(base, "e_we") - 1) * (namelist_int(base, "e_sn") - 1)
    levels = namelist_int(base, "e_vert") - 1
    env = {k: v for k, v in os.environ.items() if not k.startswith("ESM_DUMP")}   # no dumps
    env.update({"OMP_NUM_THREADS": "1"})
    res = {"machine": machine(), "wrf_exe": str(exe), "exec": prefix, "columns": columns, "levels": levels,
           "skip_steps": WRF_SKIP, "repeat": args.repeat, "runs": {}}
    for name, switch in WRF_RUNS:
        d = out / name.replace(" ", "-")
        d.mkdir(parents=True, exist_ok=True)
        for f in WRF_INPUTS:
            (d / f).write_bytes((rundir / f).read_bytes())
        # one history frame (at the start) in place of one per step
        nl = namelist_set(base, "history_interval", 100000)
        if switch:
            nl = namelist_set(nl, switch, 0)
        (d / "namelist.input").write_text(nl)
        res["runs"][name] = {"switch": switch, "ms_per_step_each": [], "wall_s_each": [], "step_ms_each": []}
    # The runs one after another, repeated in that order, so that a slow spell of the machine is shared out.
    for k in range(args.repeat):
        for name, _ in WRF_RUNS:
            d, r = out / name.replace(" ", "-"), res["runs"][name]
            for old in d.glob("wrfout_d01_*"):
                old.unlink()
            t = time.time()
            logf = d / ("wrf-%d.log" % (k + 1))
            with open(logf, "w") as log:
                # wrf.exe can crash in a library's exit handler after it has finished; its success line decides
                subprocess.run(prefix + [str(exe)], cwd=d, env=env, stdout=log, stderr=subprocess.STDOUT)
            wall = time.time() - t
            text = logf.read_text(errors="replace")
            if "SUCCESS COMPLETE WRF" not in text:
                raise SystemExit("wrf: %s did not complete; see %s\n%s" % (name, logf, text[-2000:]))
            steps = [float(m) for m in re.findall(r"Timing for main: .* ([0-9.]+) elapsed seconds", text)]
            if len(steps) <= WRF_SKIP:
                raise SystemExit("wrf: %s: %d timing lines" % (name, len(steps)))
            later = steps[WRF_SKIP:]
            r["steps"] = len(steps)
            r["ms_per_step_each"].append(1e3 * sum(later) / len(later))
            r["step_ms_each"].append([1e3 * x for x in steps])
            r["wall_s_each"].append(wall)
            print("wrf: %s (%d of %d): %d steps, %.2f ms per step after step %d"
                  % (name, k + 1, args.repeat, len(steps), r["ms_per_step_each"][-1], WRF_SKIP), flush=True)
    for r in res["runs"].values():
        # Each step does the same work in every repeat, and other programs on the machine only add time, so a step's
        # time is its shortest over the repeats; a run's time per step is the mean of those after the first steps.
        best = [min(t) for t in zip(*r["step_ms_each"])][WRF_SKIP:]
        r["ms_per_step"] = sum(best) / len(best)
    full = res["runs"]["as built"]["ms_per_step"]
    res["per_column_ms"] = {p: (full - res["runs"][r]["ms_per_step"]) / columns for p, r in WRF_PROCESSES}
    res["per_column_ms"]["total"] = sum(res["per_column_ms"].values())
    (out / "wrf.json").write_text(json.dumps(res, indent=1) + "\n")


# ---------------------------------------------------------------- runners

def serve(args):
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob("out_*.json"):
        old.unlink()
    reqs = [json.loads(line) for line in open(args.requests) if line.strip()]
    cmd = args.command + ["--serve", str(Path(args.plan).resolve())]
    print("%s: %s" % (args.label, " ".join(shlex.quote(c) for c in cmd)), flush=True)
    res = {"label": args.label, "mode": args.mode, "plan": str(Path(args.plan).resolve()), "command": cmd,
           "cwd": os.getcwd(), "machine": machine(),
           "thread_env": {k: os.environ[k] for k in THREAD_VARS if k in os.environ},
           "repos": {n: checkout(p) for n, p in (r.split("=", 1) for r in args.repo)}, "dir": str(out)}
    t0 = time.time()
    with open(out / "stderr.txt", "w") as err:
        proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=err, text=True)
        round_trips = []
        for r in reqs:
            t = time.time()
            proc.stdin.write(json.dumps({"values": r["values"], "json": str(out / ("out_%d.json" % r["step"]))}) + "\n")
            proc.stdin.flush()
            line = proc.stdout.readline()
            if not line:
                raise SystemExit("%s: the runner ended (exit %s); see %s"
                                 % (args.label, proc.wait(), out / "stderr.txt"))
            answer = json.loads(line)
            if not answer.get("ok"):
                raise SystemExit("%s: step %d: %s" % (args.label, r["step"], answer.get("error")))
            round_trips.append(time.time() - t)
            print("%s: step %d answered after %.2f s" % (args.label, r["step"], round_trips[-1]), flush=True)
        proc.stdin.close()
        code = proc.wait()
    if code != 0:
        raise SystemExit("%s: the runner exited with %d; see %s" % (args.label, code, out / "stderr.txt"))
    res["wall_s"] = time.time() - t0
    text = (out / "stderr.txt").read_text(errors="replace")
    load = re.search(r"(?m)^load ([0-9.]+) s", text)
    runs = re.findall(r"(?m)^initial state ([0-9.]+) s, run ([0-9.]+) s", text)
    if not load or len(runs) != len(reqs):
        raise SystemExit("%s: expected a load line and %d run lines in %s"
                         % (args.label, len(reqs), out / "stderr.txt"))
    th = re.search(r"(?m)^bench: julia threads (\d+) default, (\d+) interactive; BLAS threads (\d+)", text)
    if th:
        res["runner_threads"] = {"julia default": int(th.group(1)), "julia interactive": int(th.group(2)),
                                 "BLAS": int(th.group(3))}
    res["load_s"] = float(load.group(1))
    res["steps"] = [{"step": r["step"], "initial_s": float(a), "run_s": float(b), "round_trip_s": rt}
                    for r, (a, b), rt in zip(reqs, runs, round_trips)]
    res["first_s"] = res["steps"][0]["run_s"]
    later = [s["run_s"] for s in res["steps"][1:]]
    if later:
        res["later_mean_s"], res["later_min_s"], res["later_n"] = sum(later) / len(later), min(later), len(later)
    (out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    print("%s: load %.2f s, first step %.2f s%s" % (args.label, res["load_s"], res["first_s"],
          ", later steps %.3f s (mean of %d)" % (res["later_mean_s"], res["later_n"]) if later else ""), flush=True)


def julia_env(args):
    env = Path(args.env)
    env.mkdir(parents=True, exist_ok=True)
    srcs = dict(s.split("=", 1) for s in args.sources)
    srcs = {n: str(Path(p).resolve()) for n, p in srcs.items()}
    proj = Path(args.project).read_text()
    for n, p in srcs.items():
        proj, k = re.subn(r'(?m)^%s = \{path = "[^"]*"\}' % re.escape(n), '%s = {path = "%s"}' % (n, p), proj)
        if k != 1:
            raise SystemExit("julia-env: %s is not a path source of %s" % (n, args.project))
    man = Path(args.manifest).read_text()
    for n, p in srcs.items():
        man, k = re.subn(r'(?ms)^(\[\[deps\.%s\]\]\n(?:[^\[\n][^\n]*\n)*?path = )"[^"]*"' % re.escape(n),
                         r'\g<1>"%s"' % p.replace("\\", "\\\\"), man)
        if k != 1:
            raise SystemExit("julia-env: %s is not a path package of %s" % (n, args.manifest))
    (env / "Project.toml").write_text(proj)
    (env / "Manifest.toml").write_text(man)


# ---------------------------------------------------------------- table

def fmt(x, digits=2):
    return "-" if x is None else ("%.*f" % (digits, x))


def table(args):
    wrfres = json.loads((Path(args.wrf_dir) / "wrf.json").read_text())
    results = [json.loads((Path(d) / "result.json").read_text()) for d in args.results]
    m = machine()
    total = wrfres["per_column_ms"]["total"]
    lines = ["Chem column benchmark, one thread: %s, %s, %s" % (m["cpu"], m["host"], m["date"]), ""]
    lines += ["WRF-Chem (%s, %d columns of %d levels; repeats: %d; each step's shortest time over the repeats, mean "
              "of the steps after step %d; measured %s on %s)"
              % (Path(wrfres["wrf_exe"]).name, wrfres["columns"], wrfres["levels"], wrfres["repeat"],
                 wrfres["skip_steps"], wrfres["machine"]["date"], wrfres["machine"]["host"])]
    lines += ["  %-38s %12s   %s" % ("run", "ms per step", "each repeat's own mean")]
    for name, _ in WRF_RUNS:
        r = wrfres["runs"][name]
        lines.append("  %-38s %12.2f   %s" % (name, r["ms_per_step"],
                                              ", ".join("%.2f" % x for x in r["ms_per_step_each"])))
    lines += ["  %-38s %12s" % ("process (difference / columns)", "ms per column and step")]
    for p, _ in WRF_PROCESSES:
        lines.append("  %-38s %12.2f" % (p, wrfres["per_column_ms"][p]))
    lines += ["  %-38s %12.2f" % ("total", total), ""]
    if results:
        steps = sorted({s["step"] for r in results for s in r["steps"]})
        lines.append("Runners (steps %d to %d of the example's run, each started from WRF-Chem's state; seconds)"
                     % (steps[0], steps[-1]))
        lines.append("  %-16s %-10s %9s %11s %12s %11s %16s" % ("runner", "mode", "load", "first step",
                     "later steps", "later min", "per WRF-Chem"))
        for r in results:
            step = r.get("later_mean_s", r["first_s"])
            ratio = step / (total / 1e3)
            lines.append("  %-16s %-10s %9.2f %11.2f %12s %11s %16s" % (
                r["label"], r["mode"], r["load_s"], r["first_s"],
                fmt(r.get("later_mean_s"), 3) + ("" if "later_n" not in r else " (%d)" % r["later_n"]),
                fmt(r.get("later_min_s"), 3),
                "{:,.0f}".format(ratio) + ("" if "later_mean_s" in r else " (first)")))
        lines += ["", "  later steps: mean of the steps after the first (their number); per WRF-Chem: a later step "
                  "(the first step where there is no later one) over WRF-Chem's total per column and step"]
        hosts = sorted({r["machine"]["host"] for r in results} - {wrfres["machine"]["host"]})
        if hosts:
            lines.append("  WRF-Chem was timed on %s and runners on %s: the ratios compare two machines"
                         % (wrfres["machine"]["host"], ", ".join(hosts)))
        lines.append("")
        lines.append("Threads and checkouts")
        for r in results:
            th = ", ".join("%s=%s" % kv for kv in r["thread_env"].items())
            rt = r.get("runner_threads")
            rts = "; runner reports %s" % ", ".join("%s %d" % kv for kv in rt.items()) if rt else ""
            lines.append("  %s %s: %s; %s%s" % (r["label"], r["mode"], " ".join(r["command"][:-2]), th, rts))
            for n, c in r["repos"].items():
                lines.append("      %-20s %s %s%s" % (n, (c["commit"] or "?")[:12], c["path"],
                             " (files changed from the commit: %d)" % c["changed_files"] if c["changed_files"] else ""))
    text = "\n".join(lines) + "\n"
    print(text, end="")
    Path(args.out + ".txt").write_text(text)
    Path(args.out + ".json").write_text(json.dumps({"machine": m, "wrf": wrfres, "runners": results}, indent=1) + "\n")


# ---------------------------------------------------------------- compare

def flat(x, out):
    if isinstance(x, list):
        for y in x:
            flat(y, out)
    else:
        out.append(x)
    return out


def compare_states(a_path, b_path):
    """Same bits, or the largest relative difference |a - b| / max(|a|, |b|) over the values whose larger
    magnitude is at least 1e-3 of the variable's largest, with its variable (end states only)."""
    a, b = json.loads(Path(a_path).read_text())["states"], json.loads(Path(b_path).read_text())["states"]
    if set(a) != set(b):
        return "different variables"
    worst, where = 0.0, None
    for var in sorted(a):
        x, y = flat(a[var][-1], []), flat(b[var][-1], [])
        if len(x) != len(y):
            return "%s has %d and %d values" % (var, len(x), len(y))
        if x == y:
            continue
        where = where or var
        big = max((abs(v) for v in x + y if isinstance(v, (int, float)) and v == v), default=0.0)
        for u, v in zip(x, y):
            if u != v and isinstance(u, (int, float)) and isinstance(v, (int, float)) and u == u and v == v:
                mm = max(abs(u), abs(v))
                if mm > 0 and mm >= 1e-3 * big and abs(u - v) / mm > worst:
                    worst, where = abs(u - v) / mm, var
    return "same bits" if where is None else "largest relative difference %.3e (%s)" % (worst, where)


def compare(args):
    old, new = json.loads(Path(args.old).read_text()), json.loads(Path(args.new).read_text())
    print("old: %s (%s)\nnew: %s (%s)\n" % (args.old, old["machine"]["date"], args.new, new["machine"]["date"]))
    print("WRF-Chem, ms per column and step      old       new")
    for p in old["wrf"]["per_column_ms"]:
        print("  %-34s %9.2f %9.2f" % (p, old["wrf"]["per_column_ms"][p],
                                       new["wrf"]["per_column_ms"].get(p, float("nan"))))
    print("\nRunners, seconds          %-27s %-27s %s" % ("old: load / first / later", "new: load / first / later",
                                                         "later new / old"))
    olds = {(r["label"], r["mode"]): r for r in old["runners"]}
    for r in new["runners"]:
        o = olds.get((r["label"], r["mode"]))
        key = "%s %s" % (r["label"], r["mode"])
        nv = "%.2f / %.2f / %s" % (r["load_s"], r["first_s"], fmt(r.get("later_mean_s"), 3))
        if not o:
            print("  %-23s %-27s %s" % (key, "-", nv))
            continue
        ov = "%.2f / %.2f / %s" % (o["load_s"], o["first_s"], fmt(o.get("later_mean_s"), 3))
        a, b = o.get("later_mean_s", o["first_s"]), r.get("later_mean_s", r["first_s"])
        print("  %-23s %-27s %-27s %.3f" % (key, ov, nv, b / a))
        for s in r["steps"]:
            pa, pb = Path(o["dir"]) / ("out_%d.json" % s["step"]), Path(r["dir"]) / ("out_%d.json" % s["step"])
            if pa.exists() and pb.exists():
                print("      end state of step %d: %s" % (s["step"], compare_states(pa, pb)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("requests")
    p.add_argument("case")
    p.add_argument("out")
    p.add_argument("steps", nargs="+", type=int)
    p.set_defaults(fn=requests)
    p = sub.add_parser("wrf")
    p.add_argument("wrf_exe")
    p.add_argument("run_dir")
    p.add_argument("out")
    p.add_argument("--exec", default="")
    p.add_argument("--repeat", type=int, default=1)
    p.set_defaults(fn=wrf)
    p = sub.add_parser("serve")
    p.add_argument("label")
    p.add_argument("mode")
    p.add_argument("plan")
    p.add_argument("requests")
    p.add_argument("out")
    p.add_argument("--repo", action="append", default=[])
    p.add_argument("command", nargs="+")
    p.set_defaults(fn=serve)
    p = sub.add_parser("julia-env")
    p.add_argument("env")
    p.add_argument("project")
    p.add_argument("manifest")
    p.add_argument("sources", nargs="+")
    p.set_defaults(fn=julia_env)
    p = sub.add_parser("table")
    p.add_argument("wrf_dir")
    p.add_argument("out")
    p.add_argument("results", nargs="*")
    p.set_defaults(fn=table)
    p = sub.add_parser("compare")
    p.add_argument("old")
    p.add_argument("new")
    p.set_defaults(fn=compare)
    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
