import sys,numpy as np,os
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import stepdata as sd, msrun, compare as cp
c=P.case('ms364r6'); mw=msrun.case_mw(c); K=367
W=sd.wrf_state(K,'end',mw); S=sd.wrf_state(K,'start',mw); m=cp.air_mass(K)
runs={'0 (reset)':f'{c}/reset_mx_w_mix/end_{K}.npz'}
for l in ['0.001','0.01','0.1','0.5']: runs[l]=P.runs('lam', f'end_{K}_{l}.npz')
runs['1 (free)']=f'{c}/free_mx_w_mix/end_{K}.npz'
G=np.sum(np.abs(W['gas']['NH3']-S['gas']['NH3'])*m)
GN=np.sum(np.abs(W['r'][:,:,1].sum(1)-S['r'][:,:,1].sum(1))*m)
for k,f in runs.items():
    z=np.load(f)
    e=(z['gas_NH3']-W['gas']['NH3'])*m/G; en=(z['r'][:,:,1].sum(1)-W['r'][:,:,1].sum(1))*m/GN
    print(f"lam {k:10s} NH3 col err {e.sum():+.3f} abs {np.abs(e).sum():.3f} | L9 {e[8]:+.3f} L14 {e[13]:+.3f} | NO3 col {en.sum():+.3f} abs {np.abs(en).sum():.3f} | L14 NO3 S1-3 (1e-12) {' '.join(f'{x*1e12:.3f}' for x in z['r'][13,:3,1])}")
print('WRF end L14 NO3 S1-3', ' '.join(f'{x*1e12:.3f}' for x in W['r'][13,:3,1]))
