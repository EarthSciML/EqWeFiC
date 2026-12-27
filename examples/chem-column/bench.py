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
    bench.py serve <label> <mode> <plan> <requests.jsonl> <out dir> [--repo <name>=<checkout>]... [--profile]
                   [--rewarm <s>] [--reuse] -- <command>...
        Start <command> --serve <plan> (a runner that speaks `run_plan --serve`), send it the requests one at a
        time, and write <out dir>/result.json: load time and each step's time (the runner's own figures), and the
        end state of each step, out_<step>.json. Run it in the case's couplings directory. --profile: run with
        ESI_PROFILE=1 and ESI_PROFILE_JSON=<out dir>/profile.json and keep the counts the runner reports.
        --rewarm <s>: if every step took less than <s> seconds, serve them all again in the same process and keep
        the second pass (the first pass's end states go to <out dir>/pass1). --reuse: do nothing if
        <out dir>/result.json is of the same command, runner, plan and requests.
    bench.py julia-env <env dir> <Project.toml> <Manifest.toml> <name>=<package directory>...
        Write a Julia environment whose path packages are the given directories (the example's registered
        packages otherwise).
    bench.py table <wrf dir> <out stem> <result dir>...
        Print the table and write it to <out stem>.txt, with everything in it to <out stem>.json.
    bench.py compare <old bench.json> <new bench.json>
        Times of two benchmark runs side by side, and each runner's end states (same bits, or the largest
        relative difference).
    bench.py curve <out stem> <reference dir> <tolerance case> [--wrf <dir>] <point dir>...
        The cost-accuracy curve: each point's (a `serve` output directory) time per step and the difference of its
        end states from the reference's (out_<step>.json), by group of variables, with WRF-Chem as one more point
        (its end state of each step from the compact forcing, its time per column and step from <dir>/wrf.json),
        and the counts the runner reported. Writes <out stem>.txt, .json and .png.
    bench.py curve-compare <old curve.json> <new curve.json>
        Two curves side by side: each point's time per step and difference, the ratio of the times, and whether
        the end states are the same bits.

Times per step are WRF's own timing lines and the runners' own `run` times (the run of the plan and the writing of
its end state; the evaluation of the initial state is reported apart). The first step of a runner includes
whatever it compiles or warms up on first use; "later steps" is the mean of the steps after the first.
"""
import argparse
import datetime
import hashlib
import json
import os
import platform
import re
import shlex
import shutil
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
    mw = msrun.case_mw(args.case)
    hysw_out = msrun.CARRY_HYSW or msrun.case_has_hysw_out(args.case)
    tmp = "%s.%d.tmp" % (args.out, os.getpid())
    with open(tmp, "w") as f:
        for k in args.steps:
            # WRF-Chem's state at the step's start, the species KPP keeps to itself (O1D, O3P) included, as the
            # multistep driver starts a reset step.
            vals = msrun.start_values(k, msrun.wrf_start(k, mw), mw, hysw_out)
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

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def run_key(cmd, plan, requests_path, profile):
    """What a served run depends on: the command, the runner's bytes, the plan and the requests."""
    exe = shutil.which(cmd[0]) or cmd[0]
    return {"command": cmd, "runner_sha256": sha256_file(exe) if os.path.isfile(exe) else None,
            "plan_sha256": sha256_file(Path(plan) / "plan.json"), "requests_sha256": sha256_file(requests_path),
            "profile": profile}


def profile_counts(out, text):
    """The counts the runner reported. ESI_PROFILE's table on standard error (each document's evaluations and time,
    `<operator>/<kind>[@cells]`) and, where the runtime writes one, the run profile ESI_PROFILE_JSON names
    (EarthSciIntegrator's spec/profile.md: steps, rejections, trials, Jacobians, factorizations). Both are totals over
    every request the process served."""
    counts = {}
    m = re.search(r"(?m)^ESI_PROFILE: [0-9.]+ s in document evaluations\n((?:  .*\n?)*)", text)
    if m:
        docs = {}
        for line in m.group(1).splitlines():
            r = re.match(r"^  (\S+/\S+)\s+(\d+) calls\s+([0-9.]+) s", line)
            if r:
                docs[r.group(1)] = {"evaluations": int(r.group(2)), "seconds": float(r.group(3))}
        counts["documents"] = docs
    p = out / "profile.json"
    if p.exists():
        rep = json.loads(p.read_text())
        if rep.get("format") == "earthsci-integrator profile":
            counts["report"] = rep
    return counts


def serve(args):
    out = Path(args.out).resolve()
    reqs = [json.loads(line) for line in open(args.requests) if line.strip()]
    # The array parameters the requests set are named when the plan is loaded (run_plan --array-parameters,
    # EarthSciIntegrator D265): every value that is an array and not a state of the plan.
    plan_ops = json.loads((Path(args.plan) / "plan.json").read_text())["operators"]
    states = set().union(*(o.get("writes", []) for o in plan_ops.values()))
    names = sorted({k for r in reqs for k, v in r["values"].items() if isinstance(v, list) and k not in states})
    cmd = args.command + ["--serve"] + (["--array-parameters", ",".join(names)] if names else []) + \
        [str(Path(args.plan).resolve())]
    key = run_key(cmd, args.plan, args.requests, args.profile)
    if args.reuse and (out / "result.json").exists():
        if json.loads((out / "result.json").read_text()).get("key") == key:
            print("%s %s: %s holds this runner's run of this plan and these requests; not run again"
                  % (args.label, args.mode, out), flush=True)
            return
        print("%s %s: %s holds another runner's, plan's or requests' run; running again"
              % (args.label, args.mode, out), flush=True)
    out.mkdir(parents=True, exist_ok=True)
    for old in list(out.glob("out_*.json")) + [out / "profile.json", out / "result.json"]:
        if old.exists():
            old.unlink()
    shutil.rmtree(out / "pass1", ignore_errors=True)
    env = dict(os.environ)
    if args.profile:
        env.update({"ESI_PROFILE": "1", "ESI_PROFILE_JSON": str(out / "profile.json")})
    print("%s: %s" % (args.label, " ".join(shlex.quote(c) for c in cmd)), flush=True)
    res = {"label": args.label, "mode": args.mode, "plan": str(Path(args.plan).resolve()), "command": cmd,
           "cwd": os.getcwd(), "machine": machine(),
           "thread_env": {k: os.environ[k] for k in THREAD_VARS if k in os.environ},
           "repos": {n: checkout(p) for n, p in (r.split("=", 1) for r in args.repo)}, "dir": str(out), "key": key}
    t0 = time.time()
    with open(out / "stderr.txt", "w") as err:
        proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=err, text=True, env=env)

        def one_pass():
            trips = []
            for r in reqs:
                t = time.time()
                proc.stdin.write(json.dumps({"values": r["values"], "json": str(out / ("out_%d.json" % r["step"]))})
                                 + "\n")
                proc.stdin.flush()
                line = proc.stdout.readline()
                if not line:
                    raise SystemExit("%s: the runner ended (exit %s); see %s"
                                     % (args.label, proc.wait(), out / "stderr.txt"))
                answer = json.loads(line)
                if not answer.get("ok"):
                    raise SystemExit("%s: step %d: %s" % (args.label, r["step"], answer.get("error")))
                trips.append(time.time() - t)
                print("%s: step %d answered after %.2f s" % (args.label, r["step"], trips[-1]), flush=True)
            return trips

        passes = [one_pass()]
        # A step that takes less than --rewarm seconds is served a second time and timed then: the first pass includes
        # what the runner compiles or sets up on first use (about a second here).
        if args.rewarm and max(passes[0]) < args.rewarm:
            (out / "pass1").mkdir()
            for f in out.glob("out_*.json"):
                f.rename(out / "pass1" / f.name)
            print("%s: every step took less than %g s; serving them again" % (args.label, args.rewarm), flush=True)
            passes.append(one_pass())
        proc.stdin.close()
        code = proc.wait()
    if code != 0:
        raise SystemExit("%s: the runner exited with %d; see %s" % (args.label, code, out / "stderr.txt"))
    res["wall_s"] = time.time() - t0
    text = (out / "stderr.txt").read_text(errors="replace")
    load = re.search(r"(?m)^load ([0-9.]+) s", text)
    runs = re.findall(r"(?m)^initial state ([0-9.]+) s, run ([0-9.]+) s", text)
    if not load or len(runs) != len(reqs) * len(passes):
        raise SystemExit("%s: expected a load line and %d run lines in %s"
                         % (args.label, len(reqs) * len(passes), out / "stderr.txt"))
    th = re.search(r"(?m)^bench: julia threads (\d+) default, (\d+) interactive; BLAS threads (\d+)", text)
    if th:
        res["runner_threads"] = {"julia default": int(th.group(1)), "julia interactive": int(th.group(2)),
                                 "BLAS": int(th.group(3))}
    res["load_s"] = float(load.group(1))
    res["passes"] = len(passes)
    if len(passes) > 1:
        res["first_pass_run_s"] = [float(b) for _, b in runs[:len(reqs)]]
        res["passes_same_bits"] = all((out / "pass1" / f.name).read_bytes() == f.read_bytes()
                                      for f in out.glob("out_*.json"))
    runs = runs[-len(reqs):]
    res["steps"] = [{"step": r["step"], "initial_s": float(a), "run_s": float(b), "round_trip_s": rt}
                    for r, (a, b), rt in zip(reqs, runs, passes[-1])]
    res["first_s"] = res["steps"][0]["run_s"]
    later = [s["run_s"] for s in res["steps"][1:]]
    if later:
        res["later_mean_s"], res["later_min_s"], res["later_n"] = sum(later) / len(later), min(later), len(later)
    if args.profile:
        res["counts"] = profile_counts(out, text)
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


# ---------------------------------------------------------------- the cost-accuracy curve

# A value's difference from the reference is |x - x_ref| / max(|x_ref|, floor), where the floor is the larger of
# CURVE_FLOOR times the largest |x_ref| of its variable (as compare.py's relative error against WRF-Chem) and the
# absolute tolerance of the tolerance mode's time integration for that kind of value (set_astem_abstol.py, and the
# gas chemistry's atol): values near zero, and variables that are near zero everywhere, do not dominate. For the
# aerosol components the floor stays at 1e-20, the tolerance until 2026-12-27 (now 1e-17), so that the curves compare.
CURVE_FLOOR = 1e-3
CURVE_ABS_FLOOR = {"gas": 1.0,        # molecules cm-3
                   "r": 1e-20,        # mol/mol, each aerosol component and the aerosol water
                   "n": 1e-2}         # per mol
COMP_NAMES = ["sulfate", "nitrate", "chloride", "carbonate", "ammonium", "sodium", "calcium", "other inorganic",
              "organic carbon", "black carbon"]   # the components of Aerosol.r, in msrun.COMPS order
CURVE_GROUPS = ["gases"] + COMP_NAMES + ["number", "water"]


def multistep():
    sys.path.insert(0, str(HERE.parents[1] / "validation" / "wrfchem-column" / "multistep"))
    import msrun
    import stepdata as sd
    return msrun, sd


def curve_groups(st, conv):
    """{group: {variable: (array, absolute floor)}} of a state in WRF-Chem's units (gases ppmv by level, conv the
    molecules cm-3 per ppmv of each level; aerosol and water mol/mol and number 1/mol, by level and section): the
    gases, each aerosol component over the sections, number, water."""
    import numpy as np
    gas_floor = CURVE_ABS_FLOOR["gas"] / np.asarray(conv, float)
    g = {"gases": {k: (np.asarray(v, float), gas_floor) for k, v in st["gas"].items()}}
    for c, name in enumerate(COMP_NAMES):
        g[name] = {name: (np.asarray(st["r"], float)[:, :, c], CURVE_ABS_FLOOR["r"])}
    g["number"] = {"number": (np.asarray(st["n"], float), CURVE_ABS_FLOOR["n"])}
    if st.get("water") is not None:
        g["water"] = {"water": (np.asarray(st["water"], float), CURVE_ABS_FLOOR["r"])}
    return g


def curve_differences(states, refs, convs):
    """Per group, over the steps (lists of states, of reference states and of each step's conv): the number of values
    compared, the largest difference and where it is, the root mean square, and the reference's variables a state
    lacks."""
    import numpy as np
    acc = {}
    for st, ref, conv in zip(states, refs, convs):
        x = curve_groups(st, conv)
        for group, rvars in curve_groups(ref, conv).items():
            a = acc.setdefault(group, {"sq": 0.0, "n": 0, "largest": 0.0, "where": None, "missing": set()})
            for var, (r, absfloor) in rvars.items():
                if var not in x.get(group, {}):
                    a["missing"].add(var)
                    continue
                floor = np.maximum(CURVE_FLOOR * float(np.max(np.abs(r))), absfloor)
                d = np.abs(x[group][var][0] - r) / np.maximum(np.abs(r), floor)
                d = np.where(np.isfinite(d), d, np.inf)
                a["sq"] += float(np.sum(d * d))
                a["n"] += d.size
                i = int(np.argmax(d))
                if d.flat[i] > a["largest"] or a["where"] is None:
                    idx = np.unravel_index(i, d.shape)
                    where = "level %d" % (idx[0] + 1) + (", section %d" % (idx[1] + 1) if d.ndim > 1 else "")
                    a["largest"], a["where"] = float(d.flat[i]), (var + ", " if group == "gases" else "") + where
    out = {}
    for group in [g for g in CURVE_GROUPS if g in acc]:
        a = acc[group]
        if a["n"]:
            out[group] = {"values": a["n"], "largest": a["largest"], "where": a["where"],
                          "rms": (a["sq"] / a["n"]) ** 0.5, "missing": sorted(a["missing"])}
    n = sum(a["n"] for a in acc.values())
    worst = max(out, key=lambda g: out[g]["largest"])
    out["all"] = {"values": n, "largest": out[worst]["largest"], "where": worst + ": " + out[worst]["where"],
                  "rms": (sum(a["sq"] for a in acc.values()) / n) ** 0.5}
    return out


def count_summary(res):
    """Counts per step from a point's result: document evaluations by kind (ESI_PROFILE), and the run profile's
    substeps, rejections, trials, Jacobians and factorizations where the runner wrote one."""
    c = res.get("counts") or {}
    per = len(res["steps"]) * res.get("passes", 1)
    out = {}
    rep = c.get("report")
    if rep:
        out["substeps"] = sum(s["substeps"] for s in rep["subcycles"]) / per
        out["rejected"] = sum(s["rejected"] for s in rep["subcycles"]) / per
        out["trials"] = sum(s["trials"] for s in rep["subcycles"]) / per
        out["leaf steps"] = sum(s["steps"] for s in rep["leaves"]) / per
        out["leaf Jacobians"] = sum(s["jacobians"] for s in rep["leaves"]) / per
        out["solve iterations"] = sum(s["iterations"] for s in rep["solves"]) / per
        out["solve Jacobians"] = sum(s["jacobians"] for s in rep["solves"]) / per
        out["factorizations"] = (sum(s["factorizations"] for s in rep["leaves"])
                                 + sum(s["factorizations"] for s in rep["solves"])) / per
        by = {}
        for d in rep["documents"]:
            if d["at"] != "lane build":
                k = d["document"].rsplit(".", 1)[-1]
                by[k] = by.get(k, 0) + d["evaluations"]
        out["evaluations"] = {k: v / per for k, v in sorted(by.items())}
    elif c.get("documents"):
        by = {}
        for label, d in c["documents"].items():
            if label.endswith("@lanes-build"):
                continue          # building a document's lane programs, not an evaluation
            k = label.split("/", 1)[1].split("@", 1)[0]
            by[k] = by.get(k, 0) + d["evaluations"]
        out["evaluations"] = {k: v / per for k, v in sorted(by.items())}
    return out


def mode_reltol(mode):
    """The relative tolerance of a mode `tolerance-<reltol>`, else None."""
    if mode.startswith("tolerance-"):
        try:
            return float(mode.split("-", 1)[1])
        except ValueError:
            return None
    return None


def point_name(mode):
    return "tolerance " + mode.split("-", 1)[1] if mode.startswith("tolerance-") else \
        {"wrf-chem": "WRF-Chem rule"}.get(mode, mode)


def sci(x):
    return "-" if x is None else ("0" if x == 0 else "%.1e" % x)


def curve(args):
    msrun, sd = multistep()
    mw = msrun.case_mw(args.case)
    ref_dir = Path(args.reference)
    ref_res = json.loads((ref_dir / "result.json").read_text()) if (ref_dir / "result.json").exists() else None
    points = [json.loads((Path(d) / "result.json").read_text()) for d in args.points]
    steps = sorted({s["step"] for p in points for s in p["steps"]})
    for p in points:
        if sorted(s["step"] for s in p["steps"]) != steps:
            raise SystemExit("curve: %s ran steps %s, not %s" % (p["dir"], [s["step"] for s in p["steps"]], steps))
    missing = [k for k in steps if not (ref_dir / ("out_%d.json" % k)).exists()]
    if missing:
        raise SystemExit("curve: the reference %s has no end state of steps %s" % (ref_dir, missing))
    # The state compared is the chemistry state WRF-Chem carries from step to step: its gases (not the species KPP
    # keeps to itself, O1D and O3P, nor the case's stored diagnostics), the aerosol, number and water.
    wst = [sd.wrf_state(k, "end", mw) for k in steps]

    def end_state(path, k):
        st = msrun.end_state(path, k, mw)
        st["gas"] = {g: v for g, v in st["gas"].items() if g in wst[0]["gas"]}
        return st
    refs = [end_state(ref_dir / ("out_%d.json" % k), k) for k in steps]
    convs = [sd.conv_of(k) for k in steps]
    rows = []
    for p in points:
        st = [end_state(Path(p["dir"]) / ("out_%d.json" % k), k) for k in steps]
        times = [s["run_s"] for s in p["steps"]]
        rows.append({"point": point_name(p["mode"]), "mode": p["mode"], "dir": p["dir"],
                     "reltol": mode_reltol(p["mode"]),
                     "s_per_step": sum(times) / len(times), "step_s": times, "passes": p.get("passes", 1),
                     "first_pass_run_s": p.get("first_pass_run_s"), "passes_same_bits": p.get("passes_same_bits"),
                     "load_s": p["load_s"], "counts": count_summary(p), "machine": p["machine"], "repos": p["repos"],
                     "difference": curve_differences(st, refs, convs)})
    # WRF-Chem: its chemistry state at chem_driver's exit of each step (the last process's dump, kept in the
    # compact forcing), and its time per column and step from make bench's wrf.json.
    wrfjson = Path(args.wrf) / "wrf.json" if args.wrf else None
    wrfres = json.loads(wrfjson.read_text()) if wrfjson and wrfjson.exists() else None
    rows.append({"point": "WRF-Chem", "mode": "wrf", "reltol": None,
                 "s_per_step": wrfres["per_column_ms"]["total"] / 1e3 if wrfres else None,
                 "wrf": {"json": str(wrfjson), "per_column_ms": wrfres["per_column_ms"],
                         "machine": wrfres["machine"]} if wrfres else None,
                 "difference": curve_differences(wst, refs, convs)})
    ref_row = {"point": "reference" + (" (%s)" % point_name(ref_res["mode"]) if ref_res else ""), "dir": str(ref_dir),
               "mode": ref_res["mode"] if ref_res else None,
               "s_per_step": (sum(s["run_s"] for s in ref_res["steps"]) / len(ref_res["steps"])) if ref_res else None,
               "counts": count_summary(ref_res) if ref_res else {}, "machine": ref_res["machine"] if ref_res else None}
    m = machine()
    L = ["Cost-accuracy curve of the chem column's tolerance mode, one thread: %s, %s, %s" % (m["cpu"], m["host"],
         m["date"]), "",
         "Steps %s of the example's run, each started from WRF-Chem's state. Reference: %s, %s." % (
             ", ".join(map(str, steps)), ref_row["point"], ref_dir),
         "Difference from the reference at the end of the step: for each value |x - x_ref| / max(|x_ref|, floor), the "
         "floor the larger of %g x the largest |x_ref| of its variable" % CURVE_FLOOR,
         "and the integration's absolute tolerance (gases 1 molecule cm-3, aerosol and water 1e-20 mol/mol, number "
         "1e-2 per mol); over all the values (of every step), the largest and the root mean square.", ""]
    L.append("  %-22s %12s %9s %9s   %s" % ("point", "s per step", "largest", "rms", "largest at"))
    for r in rows:
        d = r["difference"]["all"]
        L.append("  %-22s %12s %9s %9s   %s" % (r["point"], fmt(r["s_per_step"], 3 if (r["s_per_step"] or 0) < 1
                 else 2), sci(d["largest"]), sci(d["rms"]), d["where"]))
    L.append("  %-22s %12s %9s %9s" % (ref_row["point"], fmt(ref_row["s_per_step"]), "0", "0"))
    L += ["", "  s per step: the runner's own run time of a step (the mean over the steps)%s; WRF-Chem: its gas "
          "chemistry, aerosol and vertical mixing per column and step (make bench, %s)."
          % (", timed on the second of two passes where a step took less than the rewarm limit"
             if any(r.get("passes", 1) > 1 for r in rows) else "",
             rows[-1]["wrf"]["json"] if rows[-1]["wrf"] else "not measured: give BENCH_WRF or run make bench"), ""]
    cols = [r for r in rows]
    L.append("By group: root mean square (largest)")
    L.append("  %-16s" % "group" + "".join(" %21s" % r["point"] for r in cols))
    for g in CURVE_GROUPS:
        if any(g in r["difference"] for r in cols):
            L.append("  %-16s" % g + "".join(" %21s" % ("%s (%s)" % (sci(r["difference"][g]["rms"]),
                     sci(r["difference"][g]["largest"])) if g in r["difference"] else "-") for r in cols))
    lacks = ["%s lacks %s" % (r["point"], ", ".join(v)) for r in cols for g, d in r["difference"].items()
             if d.get("missing") for v in [d["missing"]]]
    if lacks:
        L.append("  not compared: " + "; ".join(lacks))
    L.append("")
    counted = [r for r in rows + [ref_row] if r.get("counts")]
    if counted:
        L.append("Counts per step (the runner's own, over every pass and step served, divided by them)")
        keys = []
        for r in counted:
            for k in r["counts"]:
                if k != "evaluations" and k not in keys:
                    keys.append(k)
        kinds = sorted({k for r in counted for k in r["counts"].get("evaluations", {})})
        head = keys + ["evaluations: " + k for k in kinds]
        L.append("  %-22s" % "point" + "".join(" %14s" % h.replace("evaluations: ", "") for h in head))
        for r in counted:
            c = r["counts"]
            vals = [c.get(k) for k in keys] + [c.get("evaluations", {}).get(k) for k in kinds]
            L.append("  %-22s" % r["point"] + "".join(" %14s" % ("-" if v is None else "{:,.0f}".format(v))
                                                        for v in vals))
        L.append("  %s: evaluations of the plan's documents, by kind (ESI_PROFILE)" % ", ".join(kinds))
        L.append("")
    text = "\n".join(L) + "\n"
    print(text, end="")
    Path(args.out + ".txt").write_text(text)
    Path(args.out + ".json").write_text(json.dumps(
        {"machine": m, "steps": steps, "floor": CURVE_FLOOR, "reference": ref_row, "points": rows}, indent=1) + "\n")
    curve_plot(rows, ref_row, steps, args.out + ".png")


def curve_plot(rows, ref_row, steps, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, ink2, grid = "#191919", "#666666", "#e5e5e5"
    measures = [("largest", "largest relative difference", "#257de0"),
                ("rms", "root mean square relative difference", "#f47230")]
    fig, ax = plt.subplots(figsize=(7.5, 5.0), dpi=130)
    tol = sorted([r for r in rows if r["reltol"] is not None], key=lambda r: -r["reltol"])
    for key, label, color in measures:
        xs = [r["difference"]["all"][key] for r in tol]
        ys = [r["s_per_step"] for r in tol]
        ax.plot(xs, ys, "-o", color=color, lw=2, ms=7, mec="white", mew=1.5, label=label + ", tolerance mode")
        for r in [r for r in rows if r["reltol"] is None and r["s_per_step"]]:
            marker = "s" if r["mode"] == "wrf-chem" else "^"
            ax.plot([r["difference"]["all"][key]], [r["s_per_step"]], marker, color=color, ms=9, mec="white", mew=1.5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    xs_all = [r["difference"]["all"][k] for r in rows if r["s_per_step"] for k in ("largest", "rms")]
    ax.set_xlim(min(xs_all) / 3, max(xs_all) * 60)
    for r in tol:
        ax.annotate(r["mode"].split("-", 1)[1], (r["difference"]["all"]["largest"], r["s_per_step"]),
                    textcoords="offset points", xytext=(8, -3), fontsize=9, color=ink)
    for r in [r for r in rows if r["reltol"] is None and r["s_per_step"]]:
        ax.annotate(r["point"], (r["difference"]["all"]["largest"], r["s_per_step"]), textcoords="offset points",
                    xytext=(8, -3), fontsize=9, color=ink)
    if ref_row.get("s_per_step"):
        ax.axhline(ref_row["s_per_step"], color=ink2, lw=1, ls="--")
        ax.annotate(ref_row["point"], (ax.get_xlim()[0], ref_row["s_per_step"]), textcoords="offset points",
                    xytext=(4, 4), fontsize=9, color=ink2)
    ax.set_xlabel("difference from the reference at the end of the step (relative; see the text for the floor)",
                  color=ink, fontsize=9)
    ax.set_ylabel("time per step, s (one thread)", color=ink, fontsize=9)
    ax.set_title("Chem column, step%s %s: cost against difference (squares: WRF-Chem rule; triangles: WRF-Chem)"
                 % ("s" if len(steps) > 1 else "", ", ".join(map(str, steps))), fontsize=9, color=ink)
    ax.grid(True, which="major", color=grid, lw=0.8)
    for s in ax.spines.values():
        s.set_color(grid)
    ax.tick_params(colors=ink2, labelsize=8)
    ax.legend(fontsize=8, frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def curve_compare(args):
    old, new = json.loads(Path(args.old).read_text()), json.loads(Path(args.new).read_text())
    print("old: %s (%s)\nnew: %s (%s)\n" % (args.old, old["machine"]["date"], args.new, new["machine"]["date"]))
    print("  %-22s %-24s %-24s %9s   %s" % ("point", "old: s per step, rms", "new: s per step, rms", "new / old",
                                           "end states"))
    olds = {r["mode"]: r for r in old["points"]}
    for r in new["points"]:
        o = olds.get(r["mode"])
        nv = "%s, %s" % (fmt(r["s_per_step"], 3), sci(r["difference"]["all"]["rms"]))
        if not o:
            print("  %-22s %-24s %s" % (r["point"], "-", nv))
            continue
        ov = "%s, %s" % (fmt(o["s_per_step"], 3), sci(o["difference"]["all"]["rms"]))
        ratio = "%.3f" % (r["s_per_step"] / o["s_per_step"]) if r["s_per_step"] and o["s_per_step"] else "-"
        same = []
        if r.get("dir") and o.get("dir"):
            for k in new["steps"]:
                pa, pb = Path(o["dir"]) / ("out_%d.json" % k), Path(r["dir"]) / ("out_%d.json" % k)
                if pa.exists() and pb.exists():
                    same.append("step %d: %s" % (k, compare_states(pa, pb)))
        print("  %-22s %-24s %-24s %9s   %s" % (r["point"], ov, nv, ratio, "; ".join(same)))
    oc, nc = old["reference"], new["reference"]
    if oc.get("dir") != nc.get("dir"):
        print("\n  the two curves have different references: %s and %s" % (oc.get("dir"), nc.get("dir")))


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
    p.add_argument("--profile", action="store_true")
    p.add_argument("--rewarm", type=float, default=0.0)
    p.add_argument("--reuse", action="store_true")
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
    p = sub.add_parser("curve")
    p.add_argument("out")
    p.add_argument("reference")
    p.add_argument("case")
    p.add_argument("--wrf", default="")
    p.add_argument("points", nargs="+")
    p.set_defaults(fn=curve)
    p = sub.add_parser("curve-compare")
    p.add_argument("old")
    p.add_argument("new")
    p.set_defaults(fn=curve_compare)
    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
