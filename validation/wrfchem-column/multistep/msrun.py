#!/usr/bin/env python3
"""Multi-step driver for the EqAtmChem-SCM aerosol column (EarthSciIntegrator Rust runtime).

  msrun.py case  <src case> <new case> <step>      copy a case, defaults = WRF's chem start of <step> + its forcing
  msrun.py run   <case> <plan dir> <K0> <N> <mode> <outdir>
        mode = free  : step K0 starts from WRF's chemistry start; each next step from our end state plus
                       WRF-Chem's between-step (dynamics) increment, in mixing ratio
        mode = reset : every step starts from WRF's chemistry start of that step
     Every step: the plan's derived documents get that step's forcing and start state as defaults
     (a copy of the plan directory per step), run_plan runs it over the 60 s chemistry step.
     MSRUN_SERVE=1: one run_plan process for all the steps (run_plan --serve, EarthSciIntegrator D218):
     the plan is loaded once and each step's forcing and start state are sent to it as the run's
     values, with the same results as a plan copy per step.

Every state of the plan starts a step from a declared source (2026-12-19):
  - WRF-Chem's state: the gases of the chem array, Aerosol.r and Aerosol.n; the KPP species WRF-Chem keeps outside
    the chem array, O1D and O3P (stepdata.kpp_only); Aerosol.water_out with MSRUN_CARRY_WATER=1 and
    Aerosol.hysw_out (from the carried value with MSRUN_CARRY_HYSW=1). A reset step takes WRF-Chem's value at the
    step's start; a free step our end value of the step before plus WRF-Chem's change between its chemistry steps.
  - DEFAULT_START: the states that may start from the case's default, each with its reason. A state of kind
    "written" must be written before anything reads it in the step, and the driver checks that on the plan.
  - Our own end value of the step before: the states of DEFAULT_START that a leaf's frozen value reads before anything
    writes them in the step (held_reads; in tolerance mode Kelvin.aw and Mesa.e_salt, which the frozen deposition
    velocity reads through the particles' wet size), and Mesa.x_salt with Mesa.e_salt (CARRIED_WITH). A run
    of one plan over many steps keeps them in the same way. WRF-Chem has no value for them, so a reset step and a free
    run's first step start them from the default.
The driver refuses a plan with a state in neither, before it runs a step.
"""
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import stepdata as sd  # noqa: E402

import wrfchem_paths as P  # noqa: E402  (stepdata put validation/wrfchem-column on the path)

# EarthSciIntegrator's run_plan binary: environment variable RUN_PLAN (or config.json "run_plan"); see wrfchem_paths.py.
# The states that may start a step from the case's default: name -> (kind, reason). Kind "written": something
# writes the state before anything reads it in the step (checked on the plan by first_reads); kind "start": the
# default is the start WRF-Chem's own code gives it at every call, and nothing carries it between steps.
_PEROXY = "peroxy_hold writes it from the radical's value at the gas chemistry's start (KPP's per-call peroxy pool)"
DEFAULT_START = {
    **{f"CBMZColumn.{r}_call": ("written", _PEROXY)
       for r in ("ANO2", "C2O3", "CH3O2", "ETHP", "ISOPN", "ISOPO2", "ISOPP", "NAP", "RO2", "XO2")},
    "Aerosol.dp_wet_call": ("written", "mtc_hold writes the wet diameter at ASTEM's call"),
    "Aerosol.phase_jhyst_stored": ("written", "jhyst_store writes it after the step's MESA solve"),
    "Aerosol.phase_path_held": ("written", "phase_release writes it at ASTEM's entry"),
    "Aerosol.phase_mix_sub": ("written", "phase_jsolid writes it at each ASTEM sub-step's start"),
    "Aerosol.phase_solid_sub": ("written", "phase_jsolid writes it at each ASTEM sub-step's start"),
    "Aerosol.water_out": ("written", ("without MSRUN_CARRY_WATER: ASTEM's water diagnostic writes it first (tolerance "
                                      "mode); the WRF-Chem-rule mode reads it first and carries it")),
    "Kelvin.aw": ("written", "kelvin_start writes the Kelvin solve's start at ASTEM's entry (held_reads: a free run of the "
                             "tolerance mode carries it)"),
    "Aerosol.r_solid": ("start", ("0, MOSAIC's (aer(:, jsolid) is rebuilt at every call); in WRF-Chem-rule mode "
                                  "phase_jsolid writes it at each sub-step, in tolerance mode it has no tendency "
                                  "(Aerosol.substep_phase_held = 0)")),
    "Mesa.e_salt": ("start", ("0, MOSAIC's start of MESA: every hand-off starts with no salt solid "
                              "(couplings/mosaic_mesa_equilibrium.esm, mosaic_mesa_salt_fraction.esm); a free run of the "
                              "tolerance mode carries it (held_reads)")),
    "Mesa.x_salt": ("start", ("0, no salt solid (tolerance mode: the solid salts as fractions of the most the section can "
                              "form, couplings/mosaic_mesa_salt_fraction.esm); carried with Mesa.e_salt")),
    "MesaIon.ion_mult": ("start", "0, the shared-ion multipliers' start of every MESA solve (tolerance mode)"),
}
# A state that a free run carries whenever it carries another: the next step's first MESA solve starts from the
# fractions of the solid that Mesa.e_salt holds.
CARRIED_WITH = {"Mesa.x_salt": "Mesa.e_salt"}


def _names(e, out):
    if isinstance(e, str):
        out.add(e)
    elif isinstance(e, dict):
        for v in e.values():
            _names(v, out)
    elif isinstance(e, list):
        for v in e:
            _names(v, out)


def plan_states(plan):
    ops = json.loads((Path(plan) / "plan.json").read_text())["operators"]
    return set().union(*(o.get("writes", []) for o in ops.values()))


def _equations(doc):
    """name -> the names its equation in a derived document reads."""
    eq = {}
    for m in json.loads(doc.read_text())["models"].values():
        for e in m.get("equations", []):
            if isinstance(e.get("lhs"), str):
                eq[e["lhs"]] = set()
                _names(e["rhs"], eq[e["lhs"]])
    return eq


def _follow(eq, names):
    """What the names depend on, followed through the equations eq to the names that have none."""
    out, todo, seen = set(), list(names), set()
    while todo:
        x = todo.pop()
        if x not in seen:
            seen.add(x)
            if x in eq:
                todo += eq[x]
            else:
                out.add(x)
    return out


def held_reads(plan, name):
    """The states that the frozen values (`freeze`) of leaf <name> depend on. The plan evaluates them in a document of
    their own, <name>.held.esm, and the operator's `reads` names the frozen value, not these states."""
    doc = Path(plan) / "derived" / f"{name}.held.esm"
    if not doc.exists():
        return set()
    eq = _equations(doc)
    return _follow(eq, eq) & plan_states(plan)


def first_reads(plan):
    """(read, held): the states whose value at a step's start is read before anything writes it, in the plan's schedule order:
    a leaf reads every state it integrates and every variable it reads; a map reads what its source expressions
    reference, followed through the map document's own equations (the variable it overwrites included). held: those
    of them that a leaf's frozen value reads (held_reads)."""
    plan = Path(plan)
    p = json.loads((plan / "plan.json").read_text())
    ops = p["operators"]
    order = []

    def walk(n):
        if isinstance(n, list):
            for x in n:
                walk(x)
        elif isinstance(n, dict):
            if "leaf" in n:
                order.extend(("leaf", x) for x in (n["leaf"] if isinstance(n["leaf"], list) else [n["leaf"]]))
            if "map" in n:
                order.append(("map", n["map"]))
            for k in ("sequence", "subcycle", "every", "body", "then", "nodes"):
                if k in n:
                    walk(n[k])
    walk(p["schedule"])
    states = plan_states(plan)
    touched, read, held = set(), set(), set()
    for kind, name in order:
        o = ops[name]
        if kind == "leaf":
            h = held_reads(plan, name)
            held |= h - touched
            r, w = set(o.get("reads", [])) | set(o.get("writes", [])) | h, set()
        else:
            r = set(o.get("reads", [])) | _follow(_equations(plan / "derived" / f"{name}.map.esm"), o["map"].values())
            w = set(o["map"])
        read |= (r & states) - touched
        touched |= (r | w) & states
    return read, held


def check_sources(plan, vals):
    """Refuse a plan with a state that has no declared start (see the module's docstring). Returns the states that start
    from the case's default at every step, with their DEFAULT_START entries, and the sorted list of those that a free
    run carries from its own step before."""
    states = plan_states(plan)
    sourced = states & set(vals)
    rest = states - sourced
    unknown = sorted(rest - set(DEFAULT_START))
    if unknown:
        raise SystemExit(f"{plan}: states with no declared start, neither set from WRF-Chem nor in msrun.py's "
                         f"DEFAULT_START: {', '.join(unknown)}")
    read, held = first_reads(plan)
    carried = rest & held
    carried |= {s for s in rest if CARRIED_WITH.get(s) in carried}
    bad = sorted(s for s in rest - carried if DEFAULT_START[s][0] == "written" and s in read)
    if bad:
        raise SystemExit(f"{plan}: states that start from the case's default but are read before anything writes "
                         f"them: {', '.join(bad)} (DEFAULT_START allows them only when written first)")
    return {s: DEFAULT_START[s] for s in sorted(rest - carried)}, sorted(carried)


def wrf_start(K, mw):
    """WRF-Chem's state at step K's start, the KPP-only species included."""
    st = sd.wrf_state(K, "start", mw)
    st["gas"].update(sd.kpp_only(K, "start"))
    return st


def wrf_end(K, mw):
    st = sd.wrf_state(K, "end", mw)
    st["gas"].update(sd.kpp_only(K, "end"))
    return st
# MSRUN_CARRY_WATER=1: also start each step's stored aerosol water (Aerosol.water_out, a case-only state) from the
# carried water, as WRF-Chem carries rsub water between steps (WRF-Chem's start water in a reset run and at a free
# run's first step; our end water plus WRF-Chem's between-step increment in a free run). Needs a case whose
# Aerosol.water_out is a state (add_water_transfer_diag.py); off by default.
CARRY_WATER = os.environ.get("MSRUN_CARRY_WATER") == "1"
# MSRUN_CARRY_HYSW=1: start each step's hysteresis water -- the parameter ASTEM reads (Aerosol.hysw) and the case-only
# stored state section moving and coagulation carry (Aerosol.hysw_out, add_hysw_carry_diag.py) -- from the carried
# value: WRF-Chem's start-of-step value in a reset run and at a free run's first step, then our end value
# (Aerosol.hysw_out) plus WRF-Chem's between-step increment. Off: every step takes WRF-Chem's start-of-step value
# (Aerosol.hysw_out too, when the case has it: with add_water_mixing.py ASTEM reads it).
CARRY_HYSW = os.environ.get("MSRUN_CARRY_HYSW") == "1"
SERVE = os.environ.get("MSRUN_SERVE") == "1"


def case_mw(case):
    d = json.load(open(Path(case) / "couplings/mosaic_aerchemistry_column.esm"))
    return np.asarray(d["models"]["Column"]["variables"]["mw"]["default"], dtype=float)


def start_values(K, state, mw, set_hysw_out=CARRY_HYSW):
    """Defaults for step K: forcing + the start state {'gas' ppmv, 'r', 'n', 'hysw'}. set_hysw_out: also start the
    case's stored hysteresis water Aerosol.hysw_out from state['hysw'] (run() sets it whenever the case has it)."""
    po = sd.step_forcing(K)
    conv = sd.conv_of(K)
    for sp, x in state["gas"].items():
        po[f"CBMZColumn.{sp}"] = (np.asarray(x) * conv).tolist()
    po["Aerosol.r"] = np.asarray(state["r"]).tolist()
    po["Aerosol.n"] = np.asarray(state["n"]).tolist()
    po["Aerosol.hysw"] = np.asarray(state["hysw"]).tolist()
    if CARRY_WATER:
        po["Aerosol.water_out"] = np.asarray(state["water"]).tolist()
    if set_hysw_out:
        po["Aerosol.hysw_out"] = np.asarray(state["hysw"]).tolist()
    return po


def case_has_hysw_out(case):
    """True for a case whose Aerosol.hysw_out is a state (add_hysw_carry_diag.py). With add_water_mixing.py ASTEM
    reads it, so the driver starts it from the step's hysteresis water even without MSRUN_CARRY_HYSW."""
    d = json.load(open(Path(case) / "couplings/eqatmchem_scm_aerosol.esm"))
    return "hysw_out" in d["models"]["Aerosol"]["variables"]


# ---------------------------------------------------------------- case defaults

def set_case_default(case, path, value):
    top_f = Path(case) / "couplings/eqatmchem_scm_aerosol.esm"
    top = json.loads(top_f.read_text())
    sub, name = path.split(".", 1)
    ent = top["models"][sub]
    if "ref" in ent:
        f = (top_f.parent / ent["ref"]).resolve()
        doc = json.loads(f.read_text())
        m = doc["models"][ent["model"]] if "model" in ent else next(iter(doc["models"].values()))
        assert name in m["variables"], (path, f)
        m["variables"][name]["default"] = value
        f.write_text(json.dumps(doc, indent=1))
    else:
        ent["variables"][name]["default"] = value
        top_f.write_text(json.dumps(top, indent=1))


def make_case(src, new, K):
    src, new = Path(src), Path(new)
    if new.exists():
        shutil.rmtree(new)
    new.mkdir(parents=True)
    for d in ["components", "couplings", "lib"]:
        shutil.copytree(src / d, new / d)
    shutil.copy(src / "case_test.json", new / "case_test.json")
    mw = case_mw(new)
    vals = start_values(K, wrf_start(K, mw), mw)
    for k, v in vals.items():
        set_case_default(new, k, v)
    print(f"case {new}: {len(vals)} defaults from step {K}")


# ---------------------------------------------------------------- plan editing
def edit_plan(plan, out, vals):
    plan, out = Path(plan), Path(out)
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    shutil.copy(plan / "plan.json", out / "plan.json")
    if (plan / "plan.report.json").exists():
        shutil.copy(plan / "plan.report.json", out / "plan.report.json")
    (out / "derived").mkdir()
    seen = set()
    for f in sorted((plan / "derived").iterdir()):
        d = json.loads(f.read_text())
        for mn, m in d["models"].items():
            for vn, v in m["variables"].items():
                key = f"{mn}.{vn}"
                if key in vals:
                    assert "default" in v, (f.name, key)
                    v["default"] = vals[key]
                    seen.add(key)
        (out / "derived" / f.name).write_text(json.dumps(d))
    missing = set(vals) - seen
    assert not missing, missing


def run_step(pdir, outjson, log):
    t = time.time()
    with open(log, "w") as lf:
        r = subprocess.run([P.get("run_plan"), "--json", str(outjson), str(pdir)], stdout=lf, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise SystemExit(f"run_plan failed ({r.returncode}), see {log}")
    return time.time() - t


class Server:
    """One `run_plan --serve` process (EarthSciIntegrator D218): the plan loaded once, one run per step. The process
    starts at the first step, named the array parameters that step's values set (`--array-parameters`, D265): every
    value that is an array and not a state of the plan."""

    def __init__(self, plan, log):
        self.plan = plan
        self.log_path = log
        self.log = open(log, "a")
        self.proc = None

    def start(self, vals):
        states = plan_states(self.plan)
        names = sorted(k for k, v in vals.items() if isinstance(v, list) and k not in states)
        cmd = [P.get("run_plan"), "--serve"] + (["--array-parameters", ",".join(names)] if names else [])
        self.proc = subprocess.Popen(cmd + [str(self.plan)], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=self.log, text=True, bufsize=1)

    def run(self, vals, outjson):
        if self.proc is None:
            self.start(vals)
        t = time.time()
        self.proc.stdin.write(json.dumps({"values": vals, "json": str(outjson)}) + "\n")
        self.proc.stdin.flush()
        line = self.proc.stdout.readline()
        if not line:
            raise SystemExit(f"run_plan --serve ended ({self.proc.wait()}), see {self.log_path}")
        r = json.loads(line)
        if not r["ok"]:
            raise SystemExit(f"run_plan --serve: {r['error']}")
        return time.time() - t

    def close(self):
        if self.proc is not None:
            self.proc.stdin.close()
            self.proc.wait()
        self.log.close()


def end_state(outjson, K, mw, carried=()):
    """Our state at the end of step K in WRF's units (gas ppmv, aerosol mol/mol, 1/mol); the states of `carried` in the
    plan's units, under "carry"."""
    r = json.load(open(outjson))
    st = r["states"]
    conv = sd.conv_of(K)
    gas = {k.split(".", 1)[1]: np.asarray(v[-1]) / conv for k, v in st.items() if k.startswith("CBMZColumn.")}
    nl = conv.size
    # canonical DOFs are first-index fastest: r[lev, bin, comp]
    rr = np.asarray(st["Aerosol.r"][-1]).reshape((nl, 8, 10), order="F")
    nn = np.asarray(st["Aerosol.n"][-1]).reshape((nl, 8), order="F")
    r0 = np.asarray(st["Aerosol.r"][0]).reshape((nl, 8, 10), order="F")
    out = {"gas": gas, "r": rr, "n": nn, "r0": r0, "t": r["t"]}
    if "Aerosol.water_out" in st:
        out["water"] = np.asarray(st["Aerosol.water_out"][-1]).reshape((nl, 8), order="F")
        out["water0"] = np.asarray(st["Aerosol.water_out"][0]).reshape((nl, 8), order="F")
    if "Aerosol.hysw_out" in st:
        out["hysw"] = np.asarray(st["Aerosol.hysw_out"][-1]).reshape((nl, 8), order="F")
        out["hysw0"] = np.asarray(st["Aerosol.hysw_out"][0]).reshape((nl, 8), order="F")
    out["carry"] = {}
    for k in carried:   # shape [lev], [lev, bin] or [lev, bin, component]
        x = np.asarray(st[k][-1])
        out["carry"][k] = x.reshape({nl: (nl,), nl * 8: (nl, 8)}.get(x.size, (nl, 8, -1)), order="F")
    # case-only stage snapshots (case/add_stage_snapshots.py): Aerosol.snap_<stage>_<r|n>, written by maps mid-step
    for k, v in st.items():
        if k.startswith("Aerosol.snap_"):
            x = np.asarray(v[-1])
            out[k.split(".", 1)[1]] = x.reshape({nl * 80: (nl, 8, 10), nl * 8: (nl, 8), nl: (nl,)}[x.size], order="F")
    return out


COMPS = ["SO4", "NO3", "Cl", "CO3", "NH4", "Na", "Ca", "OIN", "OC", "BC"]


def negatives(st):
    """Count the negative entries of a state {'gas', 'r', 'n'} and locate the most negative (levels and sections 1-based)."""
    cnt, mn, where, per = 0, 0.0, "", {}
    for sp, x in st["gas"].items():
        x = np.asarray(x)
        c = int(np.sum(x < 0)); cnt += c
        if c:
            per[sp] = c
            i = int(np.argmin(x))
            if x[i] < mn:
                mn, where = float(x[i]), f"gas {sp} level {i + 1}"
    for nm, a in (("r", np.asarray(st["r"])), ("n", np.asarray(st["n"]))):
        c = int(np.sum(a < 0)); cnt += c
        if c:
            idx = np.unravel_index(int(np.argmin(a)), a.shape)
            if nm == "r":
                for ci, cn in enumerate(COMPS):
                    cc = int(np.sum(a[:, :, ci] < 0))
                    if cc:
                        per[cn] = cc
            else:
                per["number"] = c
            if a[idx] < mn:
                mn = float(a[idx])
                where = (f"{COMPS[idx[2]]} level {idx[0] + 1} section {idx[1] + 1}" if nm == "r"
                         else f"number level {idx[0] + 1} section {idx[1] + 1}")
    return {"count": cnt, "min": mn, "where": where, "by_quantity": per}


def run(case, plan, K0, N, mode, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    mw = case_mw(case)
    set_hysw_out = CARRY_HYSW or case_has_hysw_out(case)
    prev = None
    clips = {}
    checked = False
    server = Server(plan, outdir / "serve_log.txt") if SERVE else None
    for K in range(K0, K0 + N):
        done = outdir / f"end_{K}.npz"
        if done.exists():   # resume: a step already run
            z = np.load(done)
            prev = {"gas": {k[4:]: z[k] for k in z.files if k.startswith("gas_")}, "r": z["r"], "n": z["n"]}
            if "water" in z.files:
                prev["water"] = z["water"]
            if "hysw" in z.files:
                prev["hysw"] = z["hysw"]
            prev["carry"] = {k[6:]: z[k] for k in z.files if k.startswith("carry_")}
            print(f"step {K} {mode}: kept from an earlier job", flush=True)
            continue
        ws = wrf_start(K, mw)
        if mode == "reset" or prev is None:
            st = ws
        else:
            # free run: our end state plus WRF-Chem's between-step (dynamics) increment, NOT clipped:
            # a negative value is passed on as it is, counted and reported (clipping it to zero created mass)
            we_prev = wrf_end(K - 1, mw)
            st = {"gas": {}, "hysw": prev["hysw"] + (ws["hysw"] - we_prev["hysw"]) if CARRY_HYSW else ws["hysw"]}
            for sp, x in ws["gas"].items():
                st["gas"][sp] = prev["gas"][sp] + (x - we_prev["gas"][sp])
            st["r"] = prev["r"] + (ws["r"] - we_prev["r"])
            st["n"] = prev["n"] + (ws["n"] - we_prev["n"])
            if CARRY_WATER:
                st["water"] = prev["water"] + (ws["water"] - we_prev["water"])
            hy = [("hysw", st["hysw"], prev["hysw"], ws["hysw"] - we_prev["hysw"])] if CARRY_HYSW else []
            # the driver adds exactly WRF's increment and nothing else: fail loudly if it created mass
            for nm, a, b, c in [("r", st["r"], prev["r"], ws["r"] - we_prev["r"]), ("n", st["n"], prev["n"], ws["n"] - we_prev["n"])] + \
                    [(sp, st["gas"][sp], prev["gas"][sp], ws["gas"][sp] - we_prev["gas"][sp]) for sp in ws["gas"]] + hy:
                created = float(np.sum(a) - np.sum(b) - np.sum(c))
                # rounding of a sum of N terms is bounded by about N ulp of the summed magnitudes
                scale = float(np.sum(np.abs(a)) + np.sum(np.abs(b)) + np.sum(np.abs(c)))
                if abs(created) > 1e-12 * max(scale, 1e-300):
                    raise SystemExit(f"step {K}: the driver created {created:.3e} of {nm} at the step's start")
        neg = negatives(st)
        clips[K] = neg
        if neg["count"]:
            print(f"step {K} {mode}: START has {neg['count']} negative values, most negative {neg['min']:.3e} ({neg['where']})", flush=True)
        vals = start_values(K, st, mw, set_hysw_out)
        if not checked:
            defaults, carried = check_sources(plan, vals)
            print(f"{len(defaults)} states start from the case's default: "
                  + ", ".join(f"{s} ({k})" for s, (k, _) in defaults.items()), flush=True)
            if carried:
                print("read by a frozen value before the step writes them: " + ", ".join(carried)
                      + ("; carried from our step before" if mode == "free" else "; started from the case's default"),
                      flush=True)
            checked = True
        if mode == "free" and prev is not None:
            missing = [s for s in carried if s not in prev["carry"]]
            if missing:
                raise SystemExit(f"end_{K - 1}.npz has no {', '.join(missing)}: made by an earlier msrun.py or another "
                                 "plan; start the free run again in a new folder")
            vals.update({s: prev["carry"][s].tolist() for s in carried})
        pdir = outdir / f"plan_{K}"
        oj = outdir / f"out_{K}.json"
        if server:
            dt = server.run(vals, oj)
        else:
            edit_plan(plan, pdir, vals)
            dt = run_step(pdir, oj, outdir / f"log_{K}.txt")
        prev = end_state(oj, K, mw, carried)
        # check the start the run used is the one we meant
        assert np.allclose(prev["r0"], np.asarray(st["r"]), rtol=1e-14, atol=0), K
        if CARRY_WATER:
            assert np.allclose(prev["water0"], np.asarray(st["water"]), rtol=1e-14, atol=0), K
        if CARRY_HYSW:
            assert "hysw" in prev, "MSRUN_CARRY_HYSW needs a case with Aerosol.hysw_out (add_hysw_carry_diag.py)"
            assert np.allclose(prev["hysw0"], np.asarray(st["hysw"]), rtol=1e-14, atol=0), K
        # keep the end state compactly, drop the bulky json and the plan copy
        extra = {k: prev[k] for k in prev if k in ("water", "hysw") or k.startswith("snap_")}
        extra.update({f"carry_{k}": v for k, v in prev["carry"].items()})
        np.savez_compressed(outdir / f"end_{K}.npz", r=prev["r"], n=prev["n"], **extra,
                            **{f"gas_{k}": v for k, v in prev["gas"].items()})
        if not server:
            shutil.rmtree(pdir)
        if not os.environ.get("MSRUN_KEEP_JSON"):
            os.remove(oj)
        eneg = negatives(prev)
        clips[K]["end"] = eneg
        print(f"step {K} {mode}: {dt:.1f} s, negative at start {clips[K]['count']}, at end {eneg['count']}"
              + (f" (most negative {eneg['min']:.3e}, {eneg['where']})" if eneg["count"] else ""), flush=True)
    if server:
        server.close()
    cf = outdir / "negatives.json"
    old = json.load(open(cf))["negatives"] if cf.exists() else {}
    old.update({str(k): v for k, v in clips.items()})
    json.dump({"negatives": old}, open(cf, "w"), indent=1)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "case":
        make_case(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    elif cmd == "edit":
        # msrun.py edit <case> <plan> <out> <K>: the plan with step K's WRF start + forcing
        mw = case_mw(sys.argv[2])
        K = int(sys.argv[5])
        edit_plan(sys.argv[3], sys.argv[4], start_values(K, wrf_start(K, mw), mw))
    elif cmd == "run":
        run(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6], sys.argv[7])
