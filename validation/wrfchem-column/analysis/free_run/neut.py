"""Neutralization of the mid-level small sections: ratio NH4/(2 SO4 + NO3 + Cl) (mol), WRF-Chem vs the free run,
and where the free run's ammonium deficit sits relative to that cap."""
import sys, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import stepdata as sd, compare as cp, msrun
C, F = sys.argv[1], sys.argv[2]
mw = msrun.case_mw(C)
RW, RF, D, Gs = [], [], [], []
for K in range(364, 414):
    W = sd.wrf_state(K, 'end', mw); S = sd.wrf_state(K, 'start', mw); m = cp.air_mass(K)
    z = np.load(f'{F}/end_{K}.npz')['r']
    G = np.sum(np.abs(W['r'][:, :, 4].sum(1) - S['r'][:, :, 4].sum(1)) * m)
    cap = lambda r: 2 * r[:, :, 0] + r[:, :, 1] + r[:, :, 2]
    RW.append(W['r'][:, :, 4] / cap(W['r'])); RF.append(z[:, :, 4] / cap(z))
    D.append((z[:, :, 4] - W['r'][:, :, 4]) * m[:, None] / G)
RW, RF, D = map(np.array, (RW, RF, D))
sl = (slice(None), slice(7, 17), slice(0, 4))
rw, rf, d = RW[sl].ravel(), RF[sl].ravel(), D[sl].ravel()
print("mid-small cells x steps:", rw.size)
print("WRF ratio quantiles 5/25/50/75/95%:", np.round(np.percentile(rw, [5, 25, 50, 75, 95]), 4))
print("free ratio quantiles:               ", np.round(np.percentile(rf, [5, 25, 50, 75, 95]), 4))
for lo, hi in ((0, 0.98), (0.98, 0.995), (0.995, 1.005), (1.005, 2)):
    k = (rw >= lo) & (rw < hi)
    print(f"WRF ratio in [{lo}, {hi}): {k.sum():4d} cells, summed free deficit {d[k].sum()/50:+.3f} G per step, "
          f"mean free ratio {rf[k].mean():.4f}, mean WRF ratio {rw[k].mean():.4f}")
print("rest of column (outside mid-small) WRF ratio median:", np.round(np.median(RW[:, :7, :4]), 4))
for nm, X in (("WRF", RW), ("free", RF)):
    x = X[sl]
    print(f"{nm}: fraction of mid-small cells at the cap (ratio >= 0.995): {np.mean(x >= 0.995):.3f}; >= 0.98: {np.mean(x >= 0.98):.3f}; mean ratio {x.mean():.4f}")
if len(sys.argv) > 3:
    RR = []
    for K in range(364, 414):
        try: z = np.load(f'{sys.argv[3]}/end_{K}.npz')['r']
        except FileNotFoundError: continue
        RR.append((z[:, :, 4] / (2 * z[:, :, 0] + z[:, :, 1] + z[:, :, 2]))[7:17, :4])
    RR = np.array(RR)
    print(f"reset: fraction at cap >= 0.995: {np.mean(RR >= 0.995):.3f}; >= 0.98: {np.mean(RR >= 0.98):.3f}; n steps {len(RR)}")
for lo, hi in ((0, 0.98), (0.98, 0.995), (0.995, 2)):
    k = (rf >= lo) & (rf < hi)
    print(f"FREE ratio in [{lo}, {hi}): {k.sum():4d} cells, summed free deficit {d[k].sum()/50:+.3f} G per step, mean WRF ratio {rw[k].mean():.4f}")
both = (rw >= 0.995) & (rf >= 0.995)
print("both at cap:", both.sum(), "deficit", f"{d[both].sum()/50:+.3f}")
