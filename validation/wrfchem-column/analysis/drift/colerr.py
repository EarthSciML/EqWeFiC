import sys, numpy as np, os
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import compare as cp, msrun
def series(case, od, v):
    mw=msrun.case_mw(case); out=[]
    for K in cp.steps_of(od):
        o=cp.load_end(od,K); r=cp.wrf_end(K,mw); s=cp.wrf_start(K,mw); m=cp.air_mass(K)
        G=np.sum(np.abs(r[v]-s[v])*m); out.append(np.sum((o[v]-r[v])*m)/G)
    return np.array(out)
if __name__=='__main__':
    rng=np.random.default_rng(0)
    for case,od in [('ms364r4f','free_mx_w_rshf'),('ms364r6','free_mx_w_mix')]:
        c=P.case(case)
        for v in ['NH3','NO3','NH4','H2O_aer']:
            a=series(c,c+'/'+od,v)
            bs=[np.median(rng.choice(a,len(a))) for _ in range(4000)]
            print(case,v,f'median {np.median(a):+.3f} bootstrap 95% [{np.percentile(bs,2.5):+.3f},{np.percentile(bs,97.5):+.3f}] sd {a.std():.2f} lag1 autocorr {np.corrcoef(a[:-1],a[1:])[0,1]:+.2f}')
