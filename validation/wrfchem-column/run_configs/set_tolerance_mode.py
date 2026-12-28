#!/usr/bin/env python3
"""Tolerance mode for the ASTEM subcycle (EarthSciIntegrator D209-D211) and particle mixing, in place and idempotent.

usage: set_tolerance_mode.py [--hold-from <derived/astem.rhs.esm>] [--drop NAME ...] [--mesa-previous] <run config> [...]

On a config whose `astem_substeps` subcycle has a `tolerance` (WRF-rule configs, `limits` without
`tolerance`, are refused and left alone):
  - the ASTEM leaf is ROS2 (second order, a W-method) without `freeze`, without `implicit_solve` and
    without WRF's per-gas semi-implicit form (a `Rates.dt_semi` binding is dropped):
    the frozen mass-transfer coefficients lag and make the sub-step first order (D210);
  - the particle mixing leaf (`particle_mix`) freezes Aerosol.vd_mixed, each section's dry-deposition
    velocity (run-config `freeze`, EarthSciIntegrator D189): it is held at its value at the start of the
    mixing step, as WRF-Chem's dry_dep_driver computes ddvel once before vertmx, and the leaf is then linear in
    the state. The WRF-Chem-rule configs freeze it too (case/apply_mix_fidelity_case.py). Unfrozen, the velocity
    follows the surface layer's particles through MOSAIC's whole thermodynamics (phase path, ZSR water, MESA's
    solids, dry and wet size and density) at every Newton iterate, and the Jacobian differentiates through all of
    it. The chem-column example's free tolerance run failed there at chemistry step 351: the first Newton iterate
    of the theta step drove section 1's surface organic carbon from 5.4e-12 to -4.2e-11 mol/mol (the Jacobian's
    derivatives through the deposition velocity, not the mixing, set that increment), the section's dry volume
    went from 8.6e-9 to -3.2e-9 (organic carbon is most of it) and its wet volume to below zero, so its wet density
    became its mass over the volume floor and the deposition velocity rose by 0.50 m/s, to the 0.5 m/s cap
    (the section's surface number loss from 2.1e4 to 6.2e5 per mol per s at the same iterate), and the second
    Newton increment was three times the first: ConvergenceFailure at the fixed step, at every tolerance and with
    backward Euler. WRF-Chem never evaluates ddvel at such a state, since it forms it from the state before vertmx.
    Frozen, the leaf is linear, Newton converges at once and steps 351 and 352 run;
  - `tolerance.hold` lists the regime flags the ASTEM leaf reads (phase, path and case flags decided
    from the state), held over each step-doubling trial so the whole sub-step and both halves use the
    same regime (D209), plus CBMZColumn.conv (already held per step; listing it lets the runtime keep
    the trial's first sample instead of re-evaluating the held document at every step);
    Rates.liquid_skip, the flag of the evaporating-liquid shortcut, is not among them: the shortcut is off in this
    mode (Rates.skip_evaporating_liquid = 0, below), so the flag changes no rate, and holding and locating it only
    ended sub-steps at switches without effect;
  - `tolerance.reuse_jacobian` is "trial": every step of a step-doubling trial, its halves included, uses the
    Jacobian of the trial's start, and the second half takes the first half's factorization (EarthSciIntegrator
    decision D273; ROS2 is a W-method, so its order does not depend on the Jacobian);
  - `tolerance.first_step` is 1 s, the size of the first sub-step of every chemistry step (EarthSciIntegrator PR #477).
    The runtime's own estimate (D211) can be orders of magnitude too small, and the first trials then only grow it.
    The local error test applies to this sub-step as to every other;
  - MESA is left as the config has it (MOSAIC's relaxation at residual 0.01, accepted at maxiter). With
    --mesa-previous every MESA solve node of the subcycle warm-starts from its previous solution instead.
    A tighter MESA residual is not set: MOSAIC's relaxation converges only like 1/iterations and stalls on
    supersaturated salts with no liquid to form them, and Newton fails on dry bins (2026-12-08 study, D209-D211
    report); at 0.01 the starting guess moves the gases and aerosol by under 1e-4 of the step's change.

The model must have the evaporating-liquid shortcut off (Rates.skip_evaporating_liquid = 0, EqWeFiC's
default; WRF-rule cases set it to 1 in components/aerosol/mosaic/astem_rate_assembly.esm), so a
tolerance-mode case must not be a copy of a WRF-rule case's components without resetting it.

The hold list depends on the model version: an entry the ASTEM leaf does not read (directly, not only
through another entry) is refused by the planner (subcycle_hold_invalid); drop it with --drop, or
derive the list from a planned derived/astem.rhs.esm with --hold-from (the observeds whose value is a
finite set of codes decided by comparing a continuous value, or MOSAIC's phase-path template).
"""
import json
import sys

HOLD = ["Act.poor", "Conform.poor", "Conform.regime", "Eq.all_liquid", "Eq.all_solid", "I2E.msa_short",
        "I2E.poor", "Liq.case1", "Liq.case2", "Liq.eq4_on", "Liq.has_nh3", "Liq.mc_h_from_cl",
        "Liq.mc_h_from_no3", "Mix.case3", "Mix.case4", "Mix.case4a", "Mix.case4b", "Mix.on_l_nh4cl",
        "Mix.on_l_nh4no3", "Mix.wet", "NonVol.nh3_ok", "Ps.path", "Rates.n_evap_s",
        "Rates.route_mix", "Rates.semi_on", "Sol.case1", "Sol.case2", "Sol.case3", "Sol.dry_case3a",
        "Sol.on_nh4cl", "Sol.on_nh4no3", "Sol.prod_nh4cl", "Sol.prod_nh4no3", "CBMZColumn.conv"]
FIRST_STEP = 1   # s
NOTE = (" 2026-12-08 tolerance mode (EarthSciIntegrator D209-D211): ASTEM leaf ROS2 without freeze, regime "
        "flags held over each step-doubling trial (tolerance.hold){mesa}.")
NOTE_VD = (" 2026-12-15: particle mixing freezes the section deposition velocity Aerosol.vd_mixed over the mixing step, "
           "as WRF-Chem computes ddvel once before vertmx (set_tolerance_mode.py).")
NOTE_REUSE = (" 2026-12-27: tolerance.reuse_jacobian \"trial\" (EarthSciIntegrator D273, ROS2 only): one Jacobian per "
              "step-doubling trial; tolerance.first_step 1 s.")


def regime_flags(path):
    """flags.py's selection on a derived ASTEM right-hand-side document."""
    d = json.load(open(path))
    CMP = {'<', '<=', '>', '>=', '==', '!='}
    TEMPLATES = {'mesa_path'}
    eqs, states = {}, set()
    for m in d['models'].values():
        for eq in m.get('equations', []):
            if isinstance(eq['lhs'], str):
                eqs[eq['lhs']] = eq['rhs']
            elif eq['lhs'].get('op') == 'D':
                states.add(eq['lhs']['args'][0])
    varying = lambda v: v in states or v in eqs

    def names(e, out):
        if isinstance(e, str):
            out.add(e)
        elif isinstance(e, dict):
            for k, v in e.items():
                if k not in ('op', 'output_idx', 'ranges', 'name', 'wrt'):
                    names(v, out)
        elif isinstance(e, list):
            for v in e:
                names(v, out)
        return out
    finite = set()

    def fin(e, idx=()):
        if isinstance(e, (int, float)):
            return True
        if isinstance(e, str):
            return e in finite or e in idx or not varying(e)
        if isinstance(e, dict):
            op = e.get('op')
            if op == 'const' or op in CMP | {'and', 'or', 'not'}:
                return True
            if op == 'ifelse':
                return fin(e['args'][1], idx) and fin(e['args'][2], idx)
            if op in ('+', '-', '*'):
                return all(fin(a, idx) for a in e['args'])
            if op == 'faq':
                return fin(e['expr'], tuple(e.get('output_idx', ())) + tuple(idx))
            if op == 'makearray':
                return all(fin(v, idx) for v in e.get('values', []))
            if op == 'index':
                return fin(e['args'][0], idx)
            if op == 'apply_operator':
                return e['name'] in TEMPLATES
        return False
    changed = True
    while changed:
        changed = False
        for k, r in eqs.items():
            if k not in finite and isinstance(r, dict) and r.get('op') != 'const' and fin(r):
                finite.add(k)
                changed = True

    def decides(e):
        if isinstance(e, dict):
            op = e.get('op')
            if op == 'faq':
                return decides(e['expr'])
            if op in CMP:
                return any(varying(v) and v not in finite for v in names(e['args'], set()))
            if op == 'apply_operator' and e['name'] in TEMPLATES:
                return True
            return any(decides(v) for k, v in e.items() if k != 'op')
        if isinstance(e, list):
            return any(decides(v) for v in e)
        return False
    return sorted(k for k in finite if decides(eqs[k])) + ["CBMZColumn.conv"]


def find(n, key):
    if isinstance(n, dict):
        if n.get("id") == key or n.get("leaf") == key:
            return n
        for v in n.values():
            r = find(v, key)
            if r is not None:
                return r
    elif isinstance(n, list):
        for v in n:
            r = find(v, key)
            if r is not None:
                return r
    return None


args = sys.argv[1:]
hold, drop, files, mesa_previous = list(HOLD), set(), [], False
while args:
    a = args.pop(0)
    if a == "--hold-from":
        hold = regime_flags(args.pop(0))
    elif a == "--mesa-previous":
        mesa_previous = True
    elif a == "--drop":
        drop.add(args.pop(0))
    else:
        files.append(a)
hold = [h for h in hold if h not in drop]
for p in files:
    d = json.load(open(p))
    sub = find(d["schedule"], "astem_substeps")
    if sub is None or "tolerance" not in sub:
        raise SystemExit(f"{p}: no astem_substeps subcycle with a tolerance (a WRF-rule config?)")
    leaf = find(sub["subcycle"], "astem")
    leaf["alg"] = "ROS2"
    for k in ("freeze", "implicit_solve"):
        leaf.pop(k, None)
    # WRF-Chem's per-gas semi-implicit update (Rates.dt_semi bound to the sub-step) is WRF's scheme;
    # tolerance mode integrates the instantaneous rates (dt_semi = 0, the default).
    leaf.get("bind_dt", {}).pop("Rates.dt_semi", None)
    pm = find(d["schedule"], "particle_mix")
    if pm is None:
        raise SystemExit(f"{p}: no particle_mix leaf")
    pm["freeze"] = ["Aerosol.vd_mixed"]
    sub["tolerance"]["hold"] = list(hold)
    sub["tolerance"]["reuse_jacobian"] = "trial"   # EarthSciIntegrator D273, ROS2 only
    sub["tolerance"]["first_step"] = FIRST_STEP
    mesas = [n for n in sub["subcycle"]["sequence"] if n.get("solve") == "mesa"]
    if mesa_previous:
        for mesa in mesas:
            mesa["warm_start"] = "previous"
    note = NOTE.format(mesa=", MESA warm start previous" if mesa_previous else "")
    if note not in d.get("description", ""):
        d["description"] = d.get("description", "") + note
    if NOTE_REUSE not in d.get("description", ""):
        d["description"] = d.get("description", "") + NOTE_REUSE
    if NOTE_VD not in d.get("description", ""):
        d["description"] = d.get("description", "") + NOTE_VD
    json.dump(d, open(p, "w"), indent=1, ensure_ascii=False)
    print("ok", p, len(hold), "held; MESA nodes", [m.get("id") for m in mesas])
