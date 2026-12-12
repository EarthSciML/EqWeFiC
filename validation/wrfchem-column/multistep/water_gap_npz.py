#!/usr/bin/env python3
"""Aerosol water per section, ours (end_K.npz 'water', from Aerosol.water_out) against WRF-Chem's end-of-step water.
usage: water_gap_npz.py <case> <outdir> <K> [<K> ...]   (<case>: a case directory or its name under WRFCHEM_COLUMN_CASES;
       only its component molar masses are read)"""
import sys
sys.path[:0] = [str(__import__("pathlib").Path(__file__).resolve().parent), str(__import__("pathlib").Path(__file__).resolve().parents[1])]
import wrfchem_paths as P  # noqa: E402
import numpy as np, stepdata as sd, msrun
od = sys.argv[2]
mw = msrun.case_mw(P.case(sys.argv[1]))
for K in map(int, sys.argv[3:]):
    we = sd.wrf_state(K, 'end', mw)['water']
    m = sd.dump('emissions', K); am = np.asarray(m['rho'], float)*np.asarray(m['dz8w'], float)
    tot = np.sum(we.sum(1)*am)
    W = np.load(f'{od}/end_{K}.npz')['water']
    G = (W - we)*am[:, None]/tot
    ww, wo = we > 1e-14, W > 1e-14
    parts = {'both wet': ww & wo, 'ours wet, WRF dry': ~ww & wo, 'WRF wet, ours dry': ww & ~wo}
    print(f'{od.rstrip("/").split("/")[-1]} step {K}: column ours/WRF-1 {G.sum():+.3e}; ' +
          '; '.join(f'{k} {np.sum(G*v):+.3e} ({v.sum()} sections)' for k, v in parts.items()))
    b = parts['both wet']
    print('   both wet by levels: ' + ', '.join(f'{lo}-{hi} {np.sum((G*b)[lo-1:hi]):+.3e}' for lo, hi in [(1, 2), (3, 17), (18, 49), (50, 59)]))
    for k in ('ours wet, WRF dry', 'WRF wet, ours dry'):
        print(f'   {k}:', ' '.join(f'{l+1}:{s+1}' for l, s in zip(*np.nonzero(parts[k]))))
