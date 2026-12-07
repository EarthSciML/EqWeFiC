#!/usr/bin/env python3
"""Write a runnable case of a split-explicit dry-dynamics coupling from one of its tests and a run config.

    split_run_case.py <coupling.esm> <test id> <run config> <case dir> [--set name=value ...] [--end T]

couplings/eqweather_dry_ideal_split{,_open}.esm carry no meaningful default state: every test supplies the WRF
state, base state and geometry of one RK stage predictor. A case is a copy of the files the coupling needs
(couplings/, components/atmospheric_dynamics/wrf_arw_3d/, lib/) in which the test's initial conditions and parameter
overrides become the host's defaults (couplings/lib/eqweather_dry_ideal_split_state.esm), plus the run config,
written beside the coupling, which `esm plan` / `esm run` then take as they are.

The tool also enforces the two things a run config must agree with in the model and that no planner checks:

  * the acoustic substep. The external-mode filter divides by the host's dts, which must be the run config's
    split_explicit step over its substeps. The tool derives dts from the run config and refuses a test whose dts
    (the WRF run's time_step / time_step_sound, written by tools/fill_wrf_acoustic_tests.py) disagrees with it.
  * the previous-substep reads. smdiv != 0 needs AcState.p_m1 in the node's `lag` and emdiv != 0 needs AcState.mudf
    in its `carry` (EarthSciIntegrator D177); without them the damping is silently 0 and the filter its continuous
    limit, so the tool refuses such a case.
  * the TKE closure's step. A mounted EqWeatherTKE's dt (the closure's K bound, tke_rhs's lower limit and the
    positive-definite pre-update) must be the run config's step.dt. The tool sets it to step.dt, and refuses a test
    that overrides it with a different value.
  * YSU's implicit step. A mounted ysu_implicit_step.esm differences its states over dt_step, which must be the run
    config's step.dt, and needs the linearized BackwardEuler leaf with dt "step" that advances it; the tool refuses a
    case without either.

--set overrides a scalar host parameter after the test (e.g. --set smdiv=0); --end sets the run config's end time and
--dt its step (the WRF run's time_step).
"""
import argparse, json, os, shutil, sys

H = 'EqWeatherDryIdealSplit'
STATE = os.path.join('couplings', 'lib', 'eqweather_dry_ideal_split_state.esm')
# the moist documents' state (couplings/eqweather_moist_ideal_split_open.esm): its keys set this model's defaults
MOIST = (os.path.join('couplings', 'lib', 'eqweather_moist_split_state.esm'), 'EqWeatherMoistScalars')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('coupling')
    ap.add_argument('test')
    ap.add_argument('run_config')
    ap.add_argument('case')
    ap.add_argument('--set', action='append', default=[], metavar='NAME=VALUE')
    ap.add_argument('--end', type=float)
    ap.add_argument('--dt', type=float, help='the run config\'s step (the WRF run\'s time_step), before the dts check')
    ap.add_argument('--tests', help='a JSON file of further SplitTests tests (a list) to choose the test from, e.g. the '
                    'first RK stage of an end-to-end run that the document does not carry')
    a = ap.parse_args()

    repo = os.path.dirname(os.path.dirname(os.path.abspath(a.coupling)))
    if os.path.exists(a.case):
        shutil.rmtree(a.case)
    doc = json.load(open(a.coupling))
    dirs = {'couplings/lib', 'couplings/tests', 'components/atmospheric_dynamics/wrf_arw_3d',
            'components/atmospheric_dynamics/wsm6', 'lib'}
    for mnt in doc['models'].values():  # the directories of every other mounted component (the column physics) and
        r = mnt.get('ref', '')          # of the mount-edge libraries they import
        refs = [r] + [i['ref'] for i in mnt.get('expression_template_imports', []) + mnt.get('operator_imports', [])]
        for q in refs:
            if q and not q.startswith('$'):
                dirs.add(os.path.relpath(os.path.dirname(os.path.normpath(os.path.join(repo, 'couplings', q))), repo))
    for d in sorted(dirs):
        if not os.path.exists(os.path.join(a.case, d)):
            shutil.copytree(os.path.join(repo, d), os.path.join(a.case, d))
    for root, _, files in os.walk(os.path.join(a.case, 'components')):  # leaf tests are not run and are large
        for f in files:
            q = os.path.join(root, f)
            c = json.load(open(q))
            for m in c.get('models', {}).values():
                m.pop('tests', None)
            json.dump(c, open(q, 'w'))

    tm = next(k for k, m in doc['models'].items() if 'ref' not in m and 'tests' in m)  # SplitTests, SlabTests, ...
    tests = {t['id']: t for t in doc['models'][tm]['tests'] + (json.load(open(a.tests)) if a.tests else [])}
    if a.test not in tests:
        sys.exit(f'no test {a.test!r}; the tests are {sorted(tests)}')
    t = tests[a.test]
    doc['models'][tm]['tests'] = []
    json.dump(doc, open(os.path.join(a.case, 'couplings', os.path.basename(a.coupling)), 'w'), indent=1)

    sp = os.path.join(a.case, STATE)
    state = json.load(open(sp))
    host = state['models'][H]['variables']
    mp = os.path.join(a.case, MOIST[0])
    moist = json.load(open(mp))
    others = {}  # file -> document, for a key of another mounted model (lift_over mounts take a field per column)
    for k, v in list(t['initial_conditions'].items()) + list(t['parameter_overrides'].items()):
        comp, name = k.split('.', 1)
        if comp == MOIST[1] and name in moist['models'][comp]['variables']:
            moist['models'][comp]['variables'][name]['default'] = v
            continue
        if comp != H and comp in doc['models'] and 'ref' in doc['models'][comp]:
            q = os.path.normpath(os.path.join(a.case, 'couplings', doc['models'][comp]['ref']))
            od = others.setdefault(q, json.load(open(q)))
            mname = doc['models'][comp].get('model') or next(iter(od['models']))
            var = od['models'][mname]['variables'].get(name)
            if var is None:
                sys.exit(f'test key {k} is not a variable of {mname}')
            var['default'] = v
            continue
        if comp != H or name not in host:
            sys.exit(f'test key {k} is not a host variable')
        host[name]['default'] = v
    for kv in a.set:
        name, v = kv.split('=', 1)
        if name not in host or 'shape' in host[name]:
            sys.exit(f'--set {name}: not a scalar host parameter')
        host[name]['default'] = float(v)

    rc = json.load(open(a.run_config))
    if a.dt is not None:
        rc['step']['dt'] = a.dt
    sched = rc['schedule']  # the split_explicit node, alone or inside a sequence (between the terrain maps)
    node = [n for n in sched.get('sequence', [sched]) if 'split_explicit' in n][0]['split_explicit']
    dts = float(rc['step']['dt']) / int(node['substeps'])
    if abs(host['dts']['default'] - dts) > 1e-12 * dts:
        sys.exit(f'the test\'s dts {host["dts"]["default"]} s is not the run config\'s step over its substeps '
                 f'({rc["step"]["dt"]} / {node["substeps"]} = {dts} s): the run config does not match the WRF run')
    host['dts']['default'] = dts
    if host['smdiv']['default'] != 0 and 'AcState.p_m1' not in node.get('lag', []):
        sys.exit('smdiv != 0 but the run config does not lag AcState.p_m1: the divergence damping would be 0')
    if host['emdiv']['default'] != 0 and 'AcState.mudf' not in node.get('carry', []):
        sys.exit('emdiv != 0 but the run config does not carry AcState.mudf: the filter would read the current '
                 'tendency (its continuous limit), not WRF\'s previous substep')
    for comp, mnt in doc['models'].items():  # YSU's implicit step: its dt_step is the leaf's step, the run's dt
        if mnt.get('ref', '').endswith('ysu_implicit_step.esm'):
            q = os.path.normpath(os.path.join(a.case, 'couplings', mnt['ref']))
            od = others.setdefault(q, json.load(open(q)))
            v = next(iter(od['models'].values()))['variables']['dt_step']
            if abs(float(v['default']) - float(rc['step']['dt'])) > 1e-12 * float(rc['step']['dt']):
                sys.exit(f'{comp}.dt_step {v["default"]} s is not the run config\'s step {rc["step"]["dt"]} s: the '
                         f'implicit step would difference over the wrong interval')
            if not any(n.get('alg') == 'BackwardEuler' and n.get('implicit_solve') == 'linearized'
                       and n.get('dt') == 'step' for n in sched.get('sequence', [])):
                sys.exit(f'{comp} is mounted but the run config has no linearized BackwardEuler leaf with dt "step"')
    for comp, mnt in doc['models'].items():  # the TKE closure: its dt (K bound, tke_rhs's limit, the PD pre-update)
        if mnt.get('model') == 'EqWeatherTKE':  # is the big step
            q = os.path.normpath(os.path.join(a.case, 'couplings', mnt['ref']))
            od = others.setdefault(q, json.load(open(q)))
            v = od['models']['EqWeatherTKE']['variables']['dt']
            if f'{comp}.dt' not in t['parameter_overrides']:  # the closure's step is the run's step by definition
                v['default'] = float(rc['step']['dt'])
            if abs(float(v['default']) - float(rc['step']['dt'])) > 1e-12 * float(rc['step']['dt']):
                sys.exit(f'{comp}.dt {v["default"]} s is not the run config\'s step {rc["step"]["dt"]} s: the closure\'s K '
                         f'bound, tke_rhs\'s limit and the positive-definite pre-update would use the wrong step')
    json.dump(state, open(sp, 'w'), indent=1)
    json.dump(moist, open(mp, 'w'), indent=1)
    for q, od in others.items():
        json.dump(od, open(q, 'w'), indent=1)

    if a.end is not None:
        rc['time']['end'] = a.end
    rc['description'] = f'{rc.get("description", "")} Case from test {a.test}.'.strip()
    rp = os.path.join(a.case, 'couplings', os.path.basename(a.run_config))
    json.dump(rc, open(rp, 'w'), indent=1)
    print(f'case {a.case}: test {a.test}, dts {dts} s, smdiv {host["smdiv"]["default"]}, '
          f'emdiv {host["emdiv"]["default"]}; run config {rp}')


if __name__ == '__main__':
    main()
