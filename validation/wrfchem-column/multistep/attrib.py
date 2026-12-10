#!/usr/bin/env python3
"""Attribution of a free-run step's difference: one step K from WRF-Chem's start with ONE group of start quantities
taken from the free run's start (free end(K-1) + WRF's between-step increment).
usage: attrib.py <case> <plan> <free outdir> <outdir> K:group[,group...] ...
groups: gas (all gases), small (r, n of sections 1-4), sec6 (r, n of section 6), other (sections 5, 7, 8),
        water (stored water and hysteresis water), co3 (carbonate of every section), all"""
import sys, os, shutil, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[1]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import msrun, stepdata as sd
case, plan, free, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
mw = msrun.case_mw(case)
SEC = {'small': [0, 1, 2, 3], 'sec6': [5], 'other': [4, 6, 7]}
for spec in sys.argv[5:]:
    K, groups = spec.split(':'); K = int(K)
    ws = sd.wrf_state(K, 'start', mw); wp = sd.wrf_state(K - 1, 'end', mw)
    z = np.load(f'{free}/end_{K-1}.npz')
    fs = {'gas': {sp: z[f'gas_{sp}'] + (x - wp['gas'][sp]) for sp, x in ws['gas'].items()}}
    for q in ('r', 'n', 'water', 'hysw'):
        fs[q] = z[q] + (ws[q] - wp[q])
    for g in groups.split(','):
        st = {'gas': dict(ws['gas']), 'r': ws['r'].copy(), 'n': ws['n'].copy(), 'water': ws['water'].copy(),
              'hysw': ws['hysw'].copy()}
        if g in ('gas', 'all'):
            st['gas'] = fs['gas']
        if g in SEC or g == 'all':
            b = SEC.get(g, list(range(8)))
            st['r'][:, b, :] = fs['r'][:, b, :]; st['n'][:, b] = fs['n'][:, b]
        if g in ('water', 'all'):
            st['water'] = fs['water']; st['hysw'] = fs['hysw']
        if g == 'co3':
            st['r'][:, :, 3] = fs['r'][:, :, 3]
        tag = f'{K}_{g}'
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
