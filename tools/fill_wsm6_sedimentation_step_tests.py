#!/usr/bin/env python3
"""Fill the inline tests of couplings/wsm6_sedimentation_step.esm from the WSM6 dumps of the
qss_mp6_long 3-D reference run (r8 WRF build), with reference increments from WSM6's own fallout
routines run verbatim (slope_wsm6, nislfv_rain_plm, nislfv_rain_plm6 from mp_wsm6.F90, compiled
into data/eqwefic/arw_mp6/slfall/harness). Only numbers are written; the document is hand-authored.

usage: tools/fill_wsm6_sedimentation_step_tests.py   (rewrites the tests list in place)
"""
import json, subprocess, numpy as np, pathlib
DATA = pathlib.Path('/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic')
DUMPS = DATA / 'wrf_small_step/runs/qss_mp6_long/dumps'
HARNESS = DATA / 'arw_mp6/slfall/harness'
DOC = pathlib.Path(__file__).resolve().parent.parent / 'couplings/wsm6_sedimentation_step.esm'
STEPS = {60: 532, 150: 1342}          # big step -> wsm6 call of row j = 1 (calls are per row)
NY = 9
REL = 1e-11                           # Linf bound, relative to the column's largest increment
CONSTS1 = 'pidn0r pidn0s pidn0g pvtr pvts pvtg bvtr bvts bvtg qcrmin n0s n0smax alpha'.split()
CONSTS2 = 'rslopermax rslopesmax rslopegmax dicon dimax'.split()
FIELDS = ('den', 'denfac', 't', 'delz', 'qr', 'qs', 'qg', 'qi', 'xni')

def load(call):
    v = json.load(open(DUMPS / f'esm_dump_wsm6_{call}.json'))['vars']
    arr = lambda k: np.array(v[k]['data'], float).reshape(v[k]['shape'], order='F')
    return arr, (lambda k: float(v[k]['data'][0]))

def harness(cols, s):
    R = lambda a: ' '.join(repr(float(x)) for x in a)
    km = len(cols[0]['den'])
    L = [R([s(k) for k in CONSTS1]), R([s(k) for k in CONSTS2]), f'{len(cols)} {km} {s("dtcld")!r} 1']
    for c in cols:
        L += [R(c[k]) for k in FIELDS]
    out = subprocess.run([str(HARNESS)], input='\n'.join(L) + '\n', capture_output=True,
                         text=True, check=True, cwd=HARNESS.parent).stdout.split('\n')
    return [[np.array(out[8 * i + j].split(), float) for j in range(8)] for i in range(len(cols))]

def ref(values):
    return {"op": "faq", "output_idx": ["k"], "args": [], "ranges": {"k": {"from": "lev"}},
            "expr": {"op": "index", "args": [{"op": "const", "args": [], "value": [float(x) for x in values]}, "k"]}}

tests = []
for step, call0 in STEPS.items():
    cols, meta = [], []
    for j in range(1, NY + 1):
        arr, s = load(call0 + j - 1)
        for i in range(arr('qr').shape[0]):
            c = {k: arr(k)[i] for k in FIELDS}
            for k in ('qr', 'qs', 'qg', 'qi'):
                c[k] = np.maximum(c[k], 0.0)   # the harness and the component advect max(q, 0)
            cols.append(c); meta.append((j, i + 1))
    out = harness(cols, s)
    dt = s('dtcld')
    rates = []
    for c, o in zip(cols, out):
        den = c['den']
        rates.append({sp: (o[n] - den * c[q]) / (den * dt) for sp, n, q in
                      (('r', 3, 'qr'), ('s', 4, 'qs'), ('g', 5, 'qg'), ('i', 6, 'qi'))})
    # the column with the largest increment of each category (distinct columns)
    picked = []
    for sp in ('r', 's', 'g', 'i'):
        order = np.argsort([-np.max(np.abs(r[sp])) for r in rates])
        n = next(int(k) for k in order if int(k) not in picked)
        if np.max(np.abs(rates[n][sp])) > 0:
            picked.append(n)
    for n in picked:
        c, r, (j, i) = cols[n], rates[n], meta[n]
        ze = np.concatenate([[0.0], np.cumsum(c['delz'])])
        H = 'WSM6SedimentationStep.'
        asserts = []
        for sp in ('r', 's', 'g', 'i'):
            scale = float(np.max(np.abs(r[sp])))
            if scale == 0.0:
                continue
            asserts.append({"variable": f"Sed.dq{sp}_dt", "time": 0.0, "reduce": "Linf_error", "expected": 0.0,
                            "tolerance": {"abs": float(f'{REL * scale:.2e}'), "rel": 0.0}, "reference": ref(r[sp])})
        tests.append({"id": f"qss_mp6_long_step{step}_j{j}_i{i}",
            "description": (f"Reference: WRF 4.8 r8 build, em_quarter_ss with mp_physics 6 (qss_mp6_long: NX 10, NY 9, NLEV 8, dx 2 km, dt 12 s, dtcld = {dt:g} s), the WSM6 call of big step {step} on row j = {j}, column i = {i}. "
                "Inputs: the call's t, den, delz and max(q, 0) for rain, snow, graupel and ice. Expected: the fallout increment over one sub-step divided by it, (q_new - q)/dtcld, from WSM6's own slope_wsm6 -> nislfv_rain_plm (rain, iter 1; ice, iter 0) -> nislfv_rain_plm6 (snow and graupel, iter 1) run verbatim in real64 (data/eqwefic/arw_mp6/slfall/harness), including the top-two-layer loss (B16). "
                f"Each Linf bound is {REL:g} of the category's largest increment on the column: round-off, the closed form against the Fortran's sweeps. Filled by tools/fill_wsm6_sedimentation_step_tests.py."),
            "time_span": {"start": 0.0, "end": 0.0},
            "parameter_overrides": {H + "T": list(map(float, c['t'])), H + "rho": list(map(float, c['den'])),
                H + "z_w_agl": list(map(float, ze)), H + "qr": list(map(float, c['qr'])), H + "qs": list(map(float, c['qs'])),
                H + "qg": list(map(float, c['qg'])), H + "qi": list(map(float, c['qi'])), H + "mp_dtcld": dt},
            "assertions": asserts})
doc = json.load(open(DOC))
doc['models']['WSM6SedimentationStep']['tests'] = tests
open(DOC, 'w').write(json.dumps(doc, indent=1, ensure_ascii=False) + '\n')
print(len(tests), 'tests,', sum(len(t['assertions']) for t in tests), 'assertions')
