#!/usr/bin/env python3
"""Perturbation test: one step K from WRF-Chem's start plus lam times the free run's start error.
usage: lam.py <case> <plan> <free outdir> <outdir> K:lam[,lam...] [K:lam ...]
start = WRF start + lam*(free start - WRF start), free start = free end(K-1) + WRF's between-step increment (as
msrun.py free). Every state the free run carries is perturbed: gases, r, n, and with MSRUN_CARRY_WATER /
MSRUN_CARRY_HYSW the stored water and the hysteresis water. lam = 0 is the reset step, lam = 1 the free step."""
import sys, os, shutil, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[1]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import msrun, stepdata as sd
case, plan, free, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
mw = msrun.case_mw(case)
for spec in sys.argv[5:]:
    K, lams = spec.split(':'); K = int(K)
    ws = sd.wrf_state(K, 'start', mw); wp = sd.wrf_state(K - 1, 'end', mw)
    z = np.load(f'{free}/end_{K-1}.npz')
    for lam in map(float, lams.split(',')):
        st = {'gas': {}}
        for sp, x in ws['gas'].items():
            fs = z[f'gas_{sp}'] + (x - wp['gas'][sp]); st['gas'][sp] = x + lam * (fs - x)
        for q in ('r', 'n', 'water', 'hysw'):
            if q in ('water',) and not msrun.CARRY_WATER or q == 'hysw' and not msrun.CARRY_HYSW:
                st[q] = ws[q]; continue
            fs = z[q] + (ws[q] - wp[q]); st[q] = ws[q] + lam * (fs - ws[q])
        tag = f'{K}_{lam:+.3f}'
        if os.path.exists(f'{out}/end_{tag}.npz'):
            continue
        pdir = f'{out}/plan_{tag}'
        msrun.edit_plan(plan, pdir, msrun.start_values(K, st, mw, msrun.CARRY_HYSW or msrun.case_has_hysw_out(case)))
        oj = f'{out}/out_{tag}.json'
        dt = msrun.run_step(pdir, oj, f'{out}/log_{tag}.txt')
        e = msrun.end_state(oj, K, mw)
        extra = {k: e[k] for k in ('water', 'hysw') if k in e}
        np.savez_compressed(f'{out}/end_{tag}.npz', r=e['r'], n=e['n'], **extra,
                            **{f'gas_{k}': v for k, v in e['gas'].items()})
        shutil.rmtree(pdir); os.remove(oj)
        print('done', tag, f'{dt:.1f} s', flush=True)
