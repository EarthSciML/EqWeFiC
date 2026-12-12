import sys,numpy as np,os
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import stepdata as sd, msrun, compare as cp
B=P.get('cases') + '/'; mw=msrun.case_mw(B+'ms364r6')
K=int(sys.argv[1]); W=sd.wrf_state(K,'end',mw); S=sd.wrf_state(K,'start',mw); m=cp.air_mass(K)
def L(*fs):
    for f in fs:
        if os.path.exists(f): return np.load(f)
runs={'r6':L(B+f'ms364r6/reset_mx_w_mix/end_{K}.npz',B+f'ms364r6/reset_mx_w_mix_b/end_{K}.npz'),'grow+water':L(B+f'ms364r7w/chk_grow_{K}/end_{K}.npz')}
for c,nm in [(7,'OIN'),(0,'SO4'),(5,'Na'),(1,'NO3'),(4,'NH4')]:
    G=np.sum(np.abs(W['r'][:,:,c]-S['r'][:,:,c])*m[:,None])
    print(nm, ' | '.join(f"{k}: sum|err|/sum|WRF chg| {np.sum(np.abs(z['r'][:,:,c]-W['r'][:,:,c])*m[:,None])/G:.4f} per-sec " + ' '.join(f"{np.sum(np.abs(z['r'][:,b,c]-W['r'][:,b,c])*m)/G:.4f}" for b in range(8)) for k,z in runs.items() if z is not None))
G=np.sum(np.abs(W['n']-S['n'])*m[:,None])
print('num', ' | '.join(f"{k}: {np.sum(np.abs(z['n']-W['n'])*m[:,None])/G:.4f}" for k,z in runs.items() if z is not None))
for v in ['NH3','HNO3']:
    G=np.sum(np.abs(W['gas'][v]-S['gas'][v])*m)
    print(v, ' | '.join(f"{k}: {np.sum(np.abs(z['gas_'+v]-W['gas'][v])*m)/G:.4f}" for k,z in runs.items() if z is not None))
