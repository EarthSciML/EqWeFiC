#!/usr/bin/env python3
"""Units of work of WRF-Chem's chemistry and of EqWeFiC's column, step by step (make count).

    count.py same <wrfout a> <wrfout b>
        Whether two WRF-Chem history files hold the same bits in every variable (the counting build against the
        plain one: the counters must change no result).

    count.py summary <counts.jsonl> <out.json> [--steps 200-204,...]
        WRF-Chem's counts (the counting build's ESM_COUNT file: one line per step, summed over the domain's
        columns) per column and step: for every step, and the mean over each range of steps given.

    count.py profile <stderr.txt> <steps> <out.json>
        EqWeFiC's counts and times from run_plan's ESI_PROFILE=1 report (on stderr) of a replay of <steps> steps,
        per step.

    count.py table <wrf summary.json> <profile.json> [--wrf-times <wrf.json>] [--perf <perf.txt>] [--out <md>]
        The table of the comparison, process by process: WRF-Chem's count of a unit of work and ours, their ratio;
        WRF-Chem's time per unit and ours, their ratio; and the product of the two ratios against the measured
        ratio of the process's times. WRF-Chem's times of a process are the switch-off differences of the bench
        target's wrf.json; within the aerosol, they are split by a sampling profile of WRF-Chem (perf report
        --sort symbol, flat), when one is given.
"""
import argparse
import json
import re
import sys
from pathlib import Path


# ---------------------------------------------------------------- same

def same(args):
    import netCDF4
    import numpy as np
    a, b = netCDF4.Dataset(args.a), netCDF4.Dataset(args.b)
    for d in (a, b):
        d.set_auto_maskandscale(False)
    names = sorted(set(a.variables) | set(b.variables))
    differ = []
    for n in names:
        if n not in a.variables or n not in b.variables:
            differ.append((n, "only in one file"))
            continue
        x, y = np.asarray(a.variables[n][:]), np.asarray(b.variables[n][:])
        if x.shape != y.shape or x.dtype != y.dtype or x.tobytes() != y.tobytes():
            differ.append((n, "%s %s against %s %s" % (x.dtype, x.shape, y.dtype, y.shape)))
    frames = len(a.dimensions["Time"]) if "Time" in a.dimensions else 0
    if differ:
        for n, why in differ:
            print("same: %s differs (%s)" % (n, why))
        raise SystemExit("same: %d of %d variables differ" % (len(differ), len(names)))
    print("same: all %d variables of %d history frames have the same bits" % (len(names), frames))


# ---------------------------------------------------------------- summary

def parse_ranges(text):
    out = []
    for part in (text or "").split(","):
        if part.strip():
            lo, _, hi = part.partition("-")
            out.append((int(lo), int(hi or lo)))
    return out


def read_counts(path):
    steps = {}
    for line in open(path):
        r = json.loads(line)
        n = r["columns"]
        steps[r["ktau"]] = {
            "counts": {k: v / n for k, v in r["counts"].items()},
            "sections": {k: [x / n for x in v] for k, v in r["sections"].items()},
        }
    return steps


def mean_of(steps, ks):
    ks = [k for k in ks if k in steps]
    names = sorted({c for k in ks for c in steps[k]["counts"]})
    secs = sorted({c for k in ks for c in steps[k]["sections"]})
    return {
        "steps": ks,
        "counts": {c: sum(steps[k]["counts"].get(c, 0) for k in ks) / len(ks) for c in names},
        "sections": {c: [sum(steps[k]["sections"].get(c, [0] * 8)[b] for k in ks) / len(ks) for b in range(8)]
                     for c in secs},
    }


def summary(args):
    steps = read_counts(args.counts)
    out = {"per": "column and step", "steps": {str(k): v for k, v in sorted(steps.items())}, "ranges": {}}
    for lo, hi in parse_ranges(args.steps):
        out["ranges"]["%d-%d" % (lo, hi)] = mean_of(steps, range(lo, hi + 1))
    Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
    for name, r in out["ranges"].items():
        print("steps %s, per column and step:" % name)
        for c, v in r["counts"].items():
            sec = r["sections"].get(c)
            print("  %-32s %12.1f%s" % (c, v, ("   by section " + " ".join("%.0f" % x for x in sec)) if sec else ""))


# ---------------------------------------------------------------- profile

def parse_profile(text):
    """The tables of run_plan's ESI_PROFILE report: schedule nodes, leaves, solves, grouped subcycles, documents."""
    out = {"runs": [float(x) for x in re.findall(r"initial state [0-9.]+ s, run ([0-9.]+) s", text)],
           "nodes": {}, "leaves": {}, "solves": {}, "subcycles": {}, "documents": []}
    section = None
    for line in text.splitlines():
        s = line.strip()
        if s in ("schedule nodes", "leaves", "solves", "grouped subcycles", "documents"):
            section = s
            continue
        if not s or s.startswith("path ") or s.startswith("document ") or section is None:
            continue
        f = s.split()
        try:
            if section == "schedule nodes" and len(f) == 6:
                depth = (len(line) - len(line.lstrip())) // 2
                out["nodes"][f[0]] = {"kind": f[1], "invocations": int(f[2]), "seconds": float(f[3]),
                                      "self": float(f[4]), "depth": depth}
            elif section == "leaves" and len(f) == 7:
                out["leaves"][f[0]] = dict(zip(["invocations", "steps", "rejected", "jacobians", "jacobian_reuses",
                                                "factorizations"], map(int, f[1:])))
            elif section == "solves" and len(f) == 9:
                out["solves"][f[0]] = dict(zip(["invocations", "attempts", "iterations", "blocks_iterated",
                                                "jacobians", "factorizations", "start_evaluations",
                                                "observed_evaluations"], map(int, f[1:])))
            elif section == "grouped subcycles" and len(f) == 8:
                out["subcycles"][f[0]] = dict(zip(["invocations", "groups", "substeps", "rejected", "trials",
                                                   "rounds", "round_lanes"], map(int, f[1:])))
            elif section == "documents":
                m = re.match(r"(\S+)\s+(.+?)\s+(\d+)\s+(\d+)\s+([0-9.]+)\s+([0-9.]+)$", s)
                if m:
                    out["documents"].append({"document": m.group(1), "at": m.group(2),
                                             "evaluations": int(m.group(3)), "served": int(m.group(4)),
                                             "seconds": float(m.group(5))})
        except ValueError:
            pass
    return out


def profile(args):
    p = parse_profile(Path(args.stderr).read_text(errors="replace"))
    n = args.steps
    if len(p["runs"]) != n:
        raise SystemExit("profile: %d runs in the report, %d steps given" % (len(p["runs"]), n))
    p["steps"] = n
    Path(args.out).write_text(json.dumps(p, indent=1) + "\n")
    print("profile: %d steps, %.3f s per step (later steps %.3f s)"
          % (n, sum(p["runs"]) / n, sum(p["runs"][1:]) / max(1, n - 1)))


# ---------------------------------------------------------------- table

def perf_shares(path):
    """Self time by symbol (perf report --no-children --sort symbol --stdio), as fractions of all samples."""
    shares = {}
    for line in open(path, errors="replace"):
        m = re.match(r"\s*([0-9.]+)%\s+\[[.k]\]\s+(\S+)", line)
        if m:
            shares[m.group(2)] = shares.get(m.group(2), 0.0) + float(m.group(1)) / 100
    return shares


# The processes of the comparison. For each: WRF-Chem's routines (gfortran symbols, matched in lower case) for the
# split of its aerosol time by the sampling profile; our schedule nodes (ESI_PROFILE paths); and the unit of work
# with WRF-Chem's counter and ours.
MESA = (r"mesa|compute_activities|aerosol_water|bin_molality|ions_to_electrolytes|electrolytes_to_ions|"
        r"calculate_xt|adjust_solid_aerosol|adjust_liquid_aerosol|do_full_deliquescence|aerosol_phase_state|"
        r"calculate_kelvin|form_camsa2|form_caso4|absorb_|degas_")
ASTEM = (r"astem|aerosolmtc|calc_dry_n_wet_aerosol_props|form_electrolytes|conform_electrolytes|"
         r"check_aerosol_mass|map_mosaic_species|update_thermodynamic_constants|mtem_compute_log_gamz|fnlog_gamz|"
         r"fn_keq|fn_po|drh_mutual|initialize_mosaic_variables|overall_massbal|conform_aerosol|"
         r"calc_aerosol_dry_density|mean_molecular_speed|gas_diffusivity|fuchs_sutugin|equilibrium|"
         r"aerosol_water_up|compute_activities_up|mosaic_aerchem|module_mosaic_therm_mod_mosaic_|aerchemistry|"
         r"mosaic_dynamic_solver|calculate_dtmax")
OTHER_AER = r"coag|newnuc|nuc_|movesect|move_sections|mosaic_driver|mapaer"
PROCESSES = [
    {"name": "gas chemistry", "wrf_time": "gas chemistry", "nodes": ["gaschem_levels"],
     "unit": "Rosenbrock step of one level", "wrf_count": ["kpp_steps"],
     "ours": lambda p: p["leaves"]["root/gaschem_levels/root.6.subcycle"]["steps"]},
    {"name": "equilibrium (phase state, MESA)", "perf": MESA,
     "nodes": ["mesa_entry", "mesa_solve", "mesa_phase", "phase_release", "kelvin_start_entry", "kelvin_start",
               "jhyst_store", "mesa_restart", "phase_update", "phase_jsolid", "water_solid", "water_out",
               "solid_salts_mesa_entry", "solid_salts_mesa_solve", "solid_salts_mesa_phase"]
     + ["kelvin_entry_%02d" % i for i in range(1, 11)] + ["kelvin_pass_%02d" % i for i in range(1, 11)],
     "unit": "MESA solver iteration of one section", "wrf_count": ["mesa_solver_iterations"],
     "ours": lambda p: sum(v["blocks_iterated"] for v in p["solves"].values())},
    {"name": "mass transfer (ASTEM)", "perf": ASTEM,
     "nodes": ["mtc_hold", "nonvol", "conform_nonvol", "conform_entry", "hysw_store", "astem_substeps"],
     "minus": ["mesa_phase", "solid_salts_mesa_phase", "mesa_restart", "phase_update", "phase_jsolid", "water_out"],
     "unit": "ASTEM sub-step of one level", "wrf_count": ["astem_substeps"],
     "ours": lambda p: p["subcycles"]["root/astem_call/astem_substeps"]["substeps"]},
    {"name": "coagulation, nucleation, section moving", "perf": OTHER_AER, "nodes": ["section_moving", "root.11"],
     "unit": "level", "wrf_count": ["coagulation_levels"], "ours": lambda p: 59 * p["steps"]},
    {"name": "vertical mixing with dry deposition", "wrf_time": "vertical mixing with dry deposition",
     "nodes": ["gas_mixing", "root.3", "mix_floor_in", "mix_floor_out"],
     "unit": "column", "wrf_count": None, "ours": lambda p: p["steps"]},
]


def range_times(times, steps):
    """WRF-Chem's time per column of each process over the given steps (the bench target's switch-off differences,
    from each step's shortest time over the repeats); None when wrf.json has no times per step. WRF's n-th timing
    line is step (ktau) n."""
    runs = times.get("runs", {})
    if not runs or any(not r.get("step_ms_each") for r in runs.values()):
        return None
    mean = {}
    for name, r in runs.items():
        best = [min(t) for t in zip(*r["step_ms_each"])]
        mean[name] = sum(best[k - 1] for k in steps) / len(steps)
    c = times["columns"]
    out = {"gas chemistry": (mean["as built"] - mean["gas chemistry off"]) / c,
           "aerosol": (mean["as built"] - mean["aerosol off"]) / c,
           "vertical mixing with dry deposition": (mean["as built"] - mean["vertical mixing off"]) / c}
    out["total"] = sum(out.values())
    return out


def node_seconds(prof, names):
    return sum(prof["nodes"][n]["seconds"] for n in names if n in prof["nodes"])


def fmt(x, d=1):
    return "–" if x is None else ("{:,.%df}" % d).format(x)


def table(args):
    wrf = json.loads(Path(args.wrf_summary).read_text())
    rng = next(iter(wrf["ranges"].values()))
    wc = rng["counts"]
    prof = json.loads(Path(args.profiles[0]).read_text())
    n = prof["steps"]
    if not prof["leaves"] or not prof["solves"]:
        raise SystemExit("table: %s has no counts per schedule node: the runner's ESI_PROFILE report predates "
                         "EarthSciIntegrator PR #296 (merged as a3f2ebc5); give make count INTEGRATOR_DIR= a checkout "
                         "that has it, as for make bench" % args.profiles[0])
    # lane programs built on first use are a one-time cost of the first step: left out of the time per step
    builds = sum(d["seconds"] for d in prof["documents"] if d["at"] == "lane build")
    pc = None
    if args.wrf_times:
        times = json.loads(Path(args.wrf_times).read_text())
        pc = range_times(times, rng["steps"]) or times["per_column_ms"]
    shares = perf_shares(args.perf) if args.perf else {}
    aer_share = {}
    if shares:
        for pr in PROCESSES:
            if "perf" in pr:
                aer_share[pr["name"]] = sum(v for k, v in shares.items() if re.search(pr["perf"], k.lower()))
        tot = sum(aer_share.values())
        aer_share = {k: v / tot for k, v in aer_share.items()}
    out = []
    w = out.append
    w("Steps %s; per column and step. WRF-Chem: the counting build (counts) and %s (times: switch-off differences "
      "over these steps%s)."
      % ("-".join(map(str, (rng["steps"][0], rng["steps"][-1]))), args.wrf_times or "no times",
         ", the aerosol split by the sampling profile's self time" if shares else ""))
    w("Ours: run_plan's ESI_PROFILE report over %d steps (times per step without the lane programs built on first"
      " use, %.3f s)." % (n, builds))
    w("")
    w("| Process | Unit of work | WRF-Chem count | Our count | Count ratio | WRF-Chem µs per unit | Our µs per unit "
      "| Cost ratio | Time ratio (product) | WRF-Chem ms | Our ms |")
    w("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    rows = []
    for pr in PROCESSES:
        cw = sum(wc.get(k, 0) for k in pr["wrf_count"]) if pr["wrf_count"] else 1.0
        co = pr["ours"](prof) / n
        secs = node_seconds(prof, pr["nodes"]) - node_seconds(prof, pr.get("minus", []))
        if pr["name"] == "gas chemistry":
            secs -= builds
        ours_ms = 1e3 * secs / n
        wrf_ms = None
        if pc:
            if "wrf_time" in pr:
                wrf_ms = pc[pr["wrf_time"]]
            elif aer_share:
                wrf_ms = pc["aerosol"] * aer_share[pr["name"]]
        rows.append((pr, cw, co, wrf_ms, ours_ms))
        uw = None if wrf_ms is None else 1e3 * wrf_ms / cw
        uo = 1e3 * ours_ms / co
        w("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            pr["name"], pr["unit"], fmt(cw), fmt(co), fmt(co / cw, 2), fmt(uw, 2), fmt(uo, 1),
            fmt(None if uw is None else uo / uw, 0), fmt(None if wrf_ms is None else ours_ms / wrf_ms, 0),
            fmt(wrf_ms, 2), fmt(ours_ms, 1)))
    tw = sum(r[3] for r in rows if r[3] is not None)
    to = sum(r[4] for r in rows)
    w("| total of these | | | | | | | | %s | %.2f | %.1f |" % ("%.0f" % (to / tw) if tw else "–", tw, to))
    w("")
    w("WRF-Chem's other counts, per column and step: " + ", ".join(
        "%s %s" % (k, "{:,.1f}".format(v)) for k, v in sorted(wc.items())))
    text = "\n".join(out) + "\n"
    if args.out:
        Path(args.out).write_text(text)
    sys.stdout.write(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("same")
    p.add_argument("a")
    p.add_argument("b")
    p.set_defaults(func=same)
    p = sub.add_parser("summary")
    p.add_argument("counts")
    p.add_argument("out")
    p.add_argument("--steps", default="")
    p.set_defaults(func=summary)
    p = sub.add_parser("profile")
    p.add_argument("stderr")
    p.add_argument("steps", type=int)
    p.add_argument("out")
    p.set_defaults(func=profile)
    p = sub.add_parser("table")
    p.add_argument("wrf_summary")
    p.add_argument("profiles", nargs="*")
    p.add_argument("--wrf-times")
    p.add_argument("--perf")
    p.add_argument("--out")
    p.set_defaults(func=table)
    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
