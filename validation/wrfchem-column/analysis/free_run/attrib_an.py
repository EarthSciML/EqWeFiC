"""Section 6 nitrate change over the step at levels 15-17 (1e-15 mol/mol) and the mid-small ammonium end error (G),
for WRF-Chem, the reset step, the free step, and the attribution steps (one group of free-start quantities)."""
import sys, os, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import stepdata as sd, compare as cp, msrun
C, F, R, A = sys.argv[1:5]
mw = msrun.case_mw(C); L = slice(14, 17)
for K in sorted({int(f.split('_')[1]) for f in os.listdir(A) if f.startswith('end_')}):
    S = sd.wrf_state(K, 'start', mw); W = sd.wrf_state(K, 'end', mw); P = sd.wrf_state(K-1, 'end', mw); m = cp.air_mass(K)
    G = np.sum(np.abs(W['r'][:, :, 4].sum(1) - S['r'][:, :, 4].sum(1)) * m)
    fp = np.load(f'{F}/end_{K-1}.npz')['r']
    fs6 = fp[L, 5, 1].sum() + S['r'][L, 5, 1].sum() - P['r'][L, 5, 1].sum()
    def row(nm, path, start6):
        z = np.load(path)['r']
        nh = ((z[7:17, :4, 4] - W['r'][7:17, :4, 4]) * m[7:17, None]).sum() / G
        print(f"  {nm:7s} sec6 NO3 change {(z[L,5,1].sum()-start6)*1e15:+9.2f}  mid-small NH4 error {nh:+.3f}")
    print(K, f"WRF-Chem sec6 NO3 change {(W['r'][L,5,1].sum()-S['r'][L,5,1].sum())*1e15:+9.2f}")
    row('reset', f'{R}/end_{K}.npz', S['r'][L, 5, 1].sum())
    row('free', f'{F}/end_{K}.npz', fs6)
    for g in ('gas', 'small', 'sec6', 'other', 'water', 'co3', 'all'):
        p = f'{A}/end_{K}_{g}.npz'
        if os.path.exists(p):
            row(g, p, fs6 if g in ('sec6', 'all') else S['r'][L, 5, 1].sum())
