"""Where the reset run's signed error in NH4x / NO3x / H2O_aerx sits: per-step contribution of each (level, section)
cell outside the mid-level small sections to the signed column error / G (G of that x-quantity, as metrics.py),
averaged over steps.  usage: resetbias.py case run comp(4|1|water) [run2 ...]"""
import sys, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import stepdata as sd, compare as cp, msrun, metrics as mt
C, comp = sys.argv[1], sys.argv[2]
mw = msrun.case_mw(C)
keep = mt._keep_mask(sd.wrf_state(364,'end',mw)['r'].shape[0])
def field(st, z=False):
    if comp == 'water': return st['water']
    return st['r'][:,:,int(comp)]
for R in sys.argv[3:]:
    A = []
    for K in range(364, 414):
        S = sd.wrf_state(K,'start',mw); W = sd.wrf_state(K,'end',mw); m = cp.air_mass(K)
        z = np.load(f'{R}/end_{K}.npz')
        fw, fs, fo = field(W)*keep, field(S)*keep, (z['water'] if comp=='water' else z['r'][:,:,int(comp)])*keep
        G = np.sum(np.abs(fw.sum(1)-fs.sum(1))*m)
        A.append((fo-fw)*m[:,None]/G)
    A = np.array(A); a = A.mean(0)
    tot = A.sum((1,2)); lo, hi = mt.boot_ci(tot, mt.BLOCK)
    print(f"== {R.split('/')[-1]} comp {comp}: signed mean {tot.mean():+.4f} [{lo:+.4f}, {hi:+.4f}]")
    print("  per section:", ' '.join(f"{b+1}:{a[:,b].sum():+.4f}" for b in range(8)))
    lv = a.sum(1); idx = sorted(np.argsort(-np.abs(lv))[:8])
    print("  top levels:", ' '.join(f"L{i+1}:{lv[i]:+.4f}" for i in idx), "| L1-7", round(lv[:7].sum(),4), "L8-17", round(lv[7:17].sum(),4), "L18+", round(lv[17:].sum(),4))
    c = np.dstack(np.unravel_index(np.argsort(-np.abs(a).ravel())[:6], a.shape))[0]
    print("  top cells:", ' '.join(f"L{i+1}s{j+1}:{a[i,j]:+.4f}" for i,j in c))
