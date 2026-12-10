import sys, numpy as np, os
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import stepdata as sd, msrun, compare as cp
case=P.case('ms364r6')
R=[case+'/reset_mx_w_mix',case+'/reset_mx_w_mix_b']
mw=msrun.case_mw(case)
def load(d,K):
    for dd in d:
        f=f"{dd}/end_{K}.npz"
        if os.path.exists(f): return np.load(f)
for K in [364,380,400]:
    W=sd.wrf_state(K,'end',mw); S=sd.wrf_state(K,'start',mw); r=load(R,K); m=cp.air_mass(K)
    for c,nm in [(5,'Na'),(0,'SO4'),(7,'OIN'),(9,'BC')]:
        print(K,nm,'L1 per-section: WRF step change rel / our err rel (1e-5):', ' '.join(f"S{b+1} {(W['r'][0,b,c]-S['r'][0,b,c])/W['r'][0,b,c]*1e5:+.1f}/{(r['r'][0,b,c]-W['r'][0,b,c])/W['r'][0,b,c]*1e5:+.2f}" for b in range(8)))
    c=5
    print('  Na column err rel', np.sum((r['r'][:,:,c]-W['r'][:,:,c]).sum(1)*m)/np.sum(W['r'][:,:,c].sum(1)*m), ' L1..5 err rel', [(r['r'][l,:,c].sum()-W['r'][l,:,c].sum())/W['r'][l,:,c].sum() for l in range(5)])
    print('  number L1 per-section err rel 1e-5', ' '.join(f"{(r['n'][0,b]-W['n'][0,b])/W['n'][0,b]*1e5:+.2f}" for b in range(8)))
