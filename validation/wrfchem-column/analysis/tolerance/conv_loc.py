import sys, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import compare as cp
from msrun import case_mw
mw = case_mw(P.case('ms364r3'))
R = ''
import json
sets = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {'held only (before)': (P.runs('reset_ttm4'), P.runs('reset_ttm5'), P.runs('reset_ttm6')),
        'located': (P.runs('reset_ttml4'), P.runs('reset_ttml5'), P.runs('reset_ttml6'))}
V = cp.GASES + list(cp.AER)
for K in (364, 365, 366):
    s, e = cp.wrf_start(K, mw), cp.wrf_end(K, mw); m = cp.air_mass(K)
    print(f'== step {K}: column difference / |WRF one-step column change|')
    print('   ' + ' '.join(f'{v:>9}' for v in V))
    for name, (r4, r5, r6) in sets.items():
        ends = [cp.load_end(R + r, K) for r in (r4, r5, r6)]
        if any(x is None for x in ends): print(name, 'missing'); continue
        for lab, (x, y) in (('1e-4 vs 1e-5', (ends[0], ends[1])), ('1e-5 vs 1e-6', (ends[1], ends[2]))):
            row = []
            for v in V:
                dw = np.sum(e[v] * m) - np.sum(s[v] * m)
                row.append(abs(np.sum(x[v] * m) - np.sum(y[v] * m)) / abs(dw))
            print(f'   {name:20s} {lab}: ' + ' '.join(f'{r:9.1e}' for r in row))
    # per level, worst species, located and before
    for name, (r4, r5, r6) in sets.items():
        ends = [cp.load_end(R + r, K) for r in (r4, r5, r6)]
        if any(x is None for x in ends): continue
        print(f'   per level, {name}: max over species of |level diff| / |WRF one-step column change| (levels with 1e-4 vs 1e-5 above 1e-3)')
        for lev in range(59):
            d45 = max(abs((ends[0][v][lev] - ends[1][v][lev]) * m[lev]) / abs(np.sum(e[v] * m) - np.sum(s[v] * m)) for v in V)
            d56 = max(abs((ends[1][v][lev] - ends[2][v][lev]) * m[lev]) / abs(np.sum(e[v] * m) - np.sum(s[v] * m)) for v in V)
            if d45 > 1e-3 or d56 > 1e-3:
                print(f'     level {lev+1:2d}: 1e-4 vs 1e-5 {d45:8.1e}   1e-5 vs 1e-6 {d56:8.1e}')
