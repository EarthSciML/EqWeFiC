"""Which stage of the chemistry step carries the reset run's signed error (case-only stage snapshots,
add_stage_snapshots.py). For each step: our state after particle mixing, after the ASTEM call, after section moving
and at the end, against WRF-Chem's at the same points (the mosaic dump's chem_in, ms_rsub_bef, rsub_therm, and the
end of chemistry). The signed error over the cells outside the mid-level small sections (the x-quantities), per
stage, in units of G of that x-quantity (metrics.py), averaged over steps with 95% moving-block intervals; the
difference between consecutive stages is what that stage adds.

  stage_compare.py <case> <reset outdir> [comp index, default 4 = NH4] [--cells]
"""
import sys
import numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import stepdata as sd, compare as cp, msrun, metrics as mt

C, R = sys.argv[1], sys.argv[2]
c = int(sys.argv[3]) if len(sys.argv) > 3 and not sys.argv[3].startswith('-') else 4
mw = msrun.case_mw(C)
keep = mt._keep_mask(59)
ST = ['mix', 'astem', 'secmove', 'end']
E = {s: [] for s in ST}
cells = {s: 0 for s in ST}
for K in range(364, 414):
    try:
        z = np.load(f'{R}/end_{K}.npz')
    except FileNotFoundError:
        continue
    S = sd.wrf_state(K, 'start', mw); W = sd.wrf_state(K, 'end', mw); m = cp.air_mass(K)
    mo = sd.dump('mosaic', K)
    ref = {'mix': sd.chem_state(np.asarray(mo['chem_in'], float), mw)['r'],
           'astem': sd.mosaic_split(mo, 'ms_rsub_bef')['r'], 'secmove': sd.mosaic_split(mo, 'rsub_therm')['r'],
           'end': W['r']}
    ours = {'mix': z['snap_mix_r'], 'astem': z['snap_astem_r'], 'secmove': z['snap_secmove_r'], 'end': z['r']}
    G = np.sum(np.abs((W['r'][:, :, c] * keep).sum(1) - (S['r'][:, :, c] * keep).sum(1)) * m)
    for s in ST:
        e = (ours[s][:, :, c] - ref[s][:, :, c]) * keep * m[:, None] / G
        E[s].append(e.sum())
        cells[s] = cells[s] + e
n = len(E['end'])
print(f"component {msrun.COMPS[c]}, {n} steps: signed error outside the mid-level small sections after each stage / G")
prev = None
for s in ST:
    x = np.array(E[s]); lo, hi = mt.boot_ci(x, mt.BLOCK)
    add = '' if prev is None else f"   added by this stage {np.mean(x - prev):+.4f} [{mt.boot_ci(x - prev, mt.BLOCK)[0]:+.4f}, {mt.boot_ci(x - prev, mt.BLOCK)[1]:+.4f}]"
    print(f"  after {s:8s} {x.mean():+.4f} [{lo:+.4f}, {hi:+.4f}]{add}")
    prev = x
if '--cells' in sys.argv:
    for s in ST:
        a = cells[s] / n
        idx = np.dstack(np.unravel_index(np.argsort(-np.abs(a).ravel())[:6], a.shape))[0]
        print(f"  {s:8s} top cells:", ' '.join(f"L{i+1}s{j+1}:{a[i, j]:+.4f}" for i, j in idx))
