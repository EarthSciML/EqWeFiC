#!/usr/bin/env python3
"""Fill the tests of couplings/wsm6_column_step.esm (one WSM6 call on one column) from the 'wsm6' dumps of the 3-D r8
em_quarter_ss mp_physics 6 runs.

usage: CALLS=<call>,... [ESM=<binary>] [OUT=<log>] fill_wsm6_column_step_tests.py measure [<data-dir>]
       CASES=<call>:<i>,... [MEASURED=<log>] fill_wsm6_column_step_tests.py fill [<data-dir>]

<data-dir> defaults to /projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_small_step. Its runs/qss_mp6_long
holds one 'wsm6' dump per WRF row j and big step (ctessum-claude/WRF earthsciml-instrumented, the r8 build with the
inner mp_wsm6_run hooks): the inputs of the call (t, q, qc, qi, qr, qs, qg, den, p, delz, pii) and its outputs (*_out).

This only extracts numbers. A column's inputs become the host's parameters (T = t, p, rho = den, exner = pii, z_w_agl
the running sum of delz from 0, the six species); the expected values are the call's own increments over its sub-step
from its CLIPPED state, (x_out - max(x_in, 0))/dtcld (qv: (q_out - q)/dtcld), and for theta (t_out - t)/(pii dtcld),
asserted on the summed stage tendencies Tend.mp_d<x>_dt. `measure` runs every column of the CALLS dumps once at zero
tolerance and prints each field's Linf difference over the dump row's largest |expected| (the esm log goes to OUT);
`fill` writes the tests for the CASES columns, each Linf bound 1e-9 of the row's largest |expected| for that field, or
1.5 times the difference that log recorded for that column and field where that is larger (rounded up to two digits). The equations are
hand-written; this script never touches them.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DOC = os.path.join(HERE, '..', 'couplings', 'wsm6_column_step.esm')
DATA = sys.argv[2] if len(sys.argv) > 2 else '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/wrf_small_step'
RUN = 'qss_mp6_long'
M = 'WSM6ColumnStep'
SPECIES = [('qv', 'q'), ('qc', 'qc'), ('qr', 'qr'), ('qi', 'qi'), ('qs', 'qs'), ('qg', 'qg')]
VARS = [f'mp_d{s}_dt' for s, _ in SPECIES] + ['mp_dtheta_dt']


def load(call):
    v = json.load(open(f'{DATA}/runs/{RUN}/dumps/esm_dump_wsm6_{call}.json'))['vars']

    def A(k):
        x = v[k]
        a = np.array(x['data'], dtype=float)
        return a.reshape(x['shape'], order='F') if x['shape'] else a.ravel()[0]
    return A


def column(call, i):
    """Inputs and expected rates of column i (1-based, WRF its..ite) of dump `call`."""
    A = load(call)
    c = i - 1
    dt = float(A('dtcld'))
    assert int(A('loops')) == 1, 'one sub-step per call at dt = 12 s'
    ov = {f'{M}.T': A('t')[c].tolist(), f'{M}.p': A('p')[c].tolist(), f'{M}.rho': A('den')[c].tolist(),
          f'{M}.exner': A('pii')[c].tolist(),
          f'{M}.z_w_agl': np.concatenate([[0.0], np.cumsum(A('delz')[c])]).tolist(),
          f'{M}.mp_dtcld': dt, f'{M}.mp_tau': dt}
    exp = {}
    for s, d in SPECIES:
        ov[f'{M}.{s}'] = A(d)[c].tolist()
        x0 = A(d)[c] if s == 'qv' else np.maximum(A(d)[c], 0.0)   # WSM6's opening clip (Clip.clip_dq<x>_dt)
        exp[f'mp_d{s}_dt'] = (A(f'{d}_out')[c] - x0) / dt
    exp['mp_dtheta_dt'] = (A('t_out')[c] - A('t')[c]) / (A('pii')[c] * dt)
    fall = max(float(np.abs(A(k)[c]).max()) for k in ('qr', 'qs', 'qg', 'qi'))
    return ov, exp, fall


def step_row(call):
    return (call - 1) // 9 + 1, (call - 1) % 9 + 1


BOUND_NOTE = ('1e-9 of the largest |expected| of that field over the dump row, or 1.5 times the difference '
              'measured on this column where that is larger')
BINARY = os.environ.get('BINARY_NAME', 'code/.build-cache/esm-finish147-f17702787')


def row_scale(call):
    """{var: largest |expected| over every column of the dump row}."""
    sc = {}
    for i in columns(call):
        for v, r in column(call, i)[1].items():
            sc[v] = max(sc.get(v, 0.0), float(np.abs(r).max()))
    return sc


def assertion(var, ref, tol):
    return {'variable': f'Tend.{var}', 'time': 0.0, 'reduce': 'Linf_error', 'expected': 0.0,
            'tolerance': {'abs': tol, 'rel': 0.0},
            'reference': {'op': 'faq', 'output_idx': ['k'], 'args': [], 'ranges': {'k': {'from': 'lev'}},
                          'expr': {'op': 'index', 'args': [{'op': 'const', 'args': [], 'value': ref.tolist()}, 'k']}}}


def test(call, i, tol, note=''):
    """tol: {var: absolute Linf bound}."""
    ov, exp, fall = column(call, i)
    step, row = step_row(call)
    asserts = [assertion(var, ref, tol[var]) for var, ref in exp.items()]
    return {'id': f'wsm6_{RUN}_step{step}_j{row}_i{i}',
            'description': (f'Reference: WRF 4.8 r8 build (gfortran -fdefault-real-8; code/.build-cache/wrf-r8-mp6, '
                            f'ctessum-claude/WRF earthsciml-instrumented 735351d8, the wsm6 dump with the mp_wsm6_run '
                            f'hooks), em_quarter_ss with mp_physics 6, moist_adv_opt 0, open x and y, NX 10, NY 9, NLEV 8, '
                            f'dx 2 km, dt 12 s (one WSM6 sub-step per call, dtcld = 12 s); the WSM6 call of big step '
                            f'{step} on row j = {row}, column i = {i}, pulled from the 3-D run. Inputs: the call\'s t, q, '
                            f'qc, qr, qi, qs, qg, den, p, pii and delz. Expected: the call\'s own increments over its '
                            f'sub-step from its clipped state, (x_out - max(x_in, 0))/dtcld (qv and theta unclipped; theta '
                            f'(t_out - t)/(pii dtcld)), against the summed tendencies mp_d<x>_dt of the finite-step '
                            f'fallout and the process stages, evaluated in WSM6\'s order (the processes on the fallen '
                            f'column). They telescope to the call\'s increment, so this is an accuracy claim: each Linf '
                            f'bound is {BOUND_NOTE}, measured with {BINARY} (tools/fill_wsm6_column_step_tests.py measure; '
                            f'data/eqwefic/notes/arw_moist_3d.md).{note} Filled by tools/fill_wsm6_column_step_tests.py.'),
            'time_span': {'start': 0.0, 'end': 0.0}, 'parameter_overrides': ov, 'assertions': asserts}


def write(tests):
    doc = json.load(open(DOC))
    m = doc['models'][M]
    old = {t['id']: t for t in m.get('tests', [])}
    old.update({t['id']: t for t in tests})
    m['tests'] = list(old.values())
    json.dump(doc, open(DOC, 'w'), indent=1)
    open(DOC, 'a').write('\n')
    print(os.path.basename(DOC), len(m['tests']), 'tests')


def columns(call):
    return range(1, load(call)('t').shape[0] + 1)


def measure(calls, esm, out):
    """Run every column of `calls` with zero tolerance and print each field's Linf error over its largest |expected|."""
    import re
    import subprocess
    tests, scale = [], {}
    for call in calls:
        for i in columns(call):
            t = test(call, i, {v: 0.0 for v in VARS})
            tests.append(t)
            _, exp, fall = column(call, i)
            scale[t['id']] = ({v: float(np.abs(r).max()) for v, r in exp.items()}, fall)
    doc = json.load(open(DOC))
    doc['models'][M]['tests'] = tests
    probe = os.path.join(os.path.dirname(DOC), '_measure_wsm6_column_step.esm')
    json.dump(doc, open(probe, 'w'), indent=1)
    try:
        log = subprocess.run([esm, 'test', probe], capture_output=True, text=True).stdout
    finally:
        os.remove(probe)
    open(out, 'w').write(log)
    err = {}
    for tid, var, act in re.findall(r':: \S+/(\S+)\[\d+\] \(\S+?\.(\S+)@t=0\.0\) — FAIL\n\s+actual=(\S+)', log):
        err.setdefault(tid, {})[var] = float(act)
    rows = []
    rows_sc = {call: row_scale(call) for call in calls}
    for tid, (mx, fall) in scale.items():
        step, row = map(int, tid.split('_step')[1].replace('_j', ' ').split('_i')[0].split())
        mx = rows_sc[(step - 1) * 9 + row]
        r = {v: err.get(tid, {}).get(v, 0.0) / mx[v] if mx[v] > 0 else 0.0 for v in mx}
        rows.append((tid, fall, r))
        print(f'{tid:40s} fall {fall:9.2e} ' + ' '.join(f'{v[4:-3]} {x:8.1e}' for v, x in r.items()))
    return rows


def measured(path):
    """{test id: {var: Linf error}} from a `measure` run's esm output."""
    import re
    err = {}
    for tid, var, act in re.findall(r':: \S+/(\S+)\[\d+\] \(\S+?\.(\S+)@t=0\.0\) — FAIL\n\s+actual=(\S+)', open(path).read()):
        err.setdefault(tid, {})[var] = float(act)
    return err


def bound(e):
    """1.5 times the measured error, rounded up to two significant digits (0 stays 0: an exact zero is bitwise)."""
    if e == 0.0:
        return 0.0
    x = 1.5 * e
    m = 10.0 ** (np.floor(np.log10(x)) - 1)
    return float('%.2g' % (np.ceil(x / m) * m))


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'fill'
    ESM = os.environ.get('ESM', os.path.join(HERE, '..', 'esm'))
    if mode == 'measure':
        calls = [int(c) for c in os.environ['CALLS'].split(',')]
        measure(calls, ESM, os.environ.get('OUT', f'{DATA}/../arw_mp6/wsm6_column_measure.out'))
    else:
        # CASES: call:i, bounded by 1.5 times what `measure` recorded for that column in MEASURED
        err = measured(os.environ.get('MEASURED', f'{DATA}/../arw_mp6/wsm6_measure.out'))
        tests = []
        for c in os.environ['CASES'].split(','):
            call, i = map(int, c.split(':'))
            step, row = step_row(call)
            e = err.get(f'wsm6_{RUN}_step{step}_j{row}_i{i}', {})
            sc = row_scale(call)
            tests.append(test(call, i, {v: max(bound(1e-9 * sc[v] / 1.5), bound(e.get(v, 0.0))) for v in VARS}))
        write(tests)
