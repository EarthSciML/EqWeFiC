import sys, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import stepdata as sd, compare as cp, msrun
case=P.case('ms364r6')
F=case+'/free_mx_w_mix'; R=[case+'/reset_mx_w_mix',case+'/reset_mx_w_mix_b']
mw=msrun.case_mw(case)
def load(d,K):
    import os
    for dd in ([d] if isinstance(d,str) else d):
        f=f"{dd}/end_{K}.npz"
        if os.path.exists(f):
            z=np.load(f); return z
def qty(gas,r,water=None):
    # per level mol/mol
    q={}
    q['NH3']=gas['NH3']*1e-6; q['HNO3']=gas['HNO3']*1e-6; q['HCl']=gas['HCl']*1e-6
    q['NH4']=r[:,:,4].sum(1); q['NO3']=r[:,:,1].sum(1); q['Cl']=r[:,:,2].sum(1)
    q['TNH']=q['NH3']+q['NH4']; q['TNO3']=q['HNO3']+q['NO3']; q['TCl']=q['HCl']+q['Cl']
    if water is not None: q['W']=water.sum(1)
    return q
def wq(K,where):
    s=sd.wrf_state(K,where,mw); return qty(s['gas'],s['r'],s['water'])
def oq(z):
    gas={k[4:]:z[k] for k in z.files if k.startswith('gas_')}
    return qty(gas,z['r'],z['water'] if 'water' in z.files else None)
V=['NH3','NH4','TNH','HNO3','NO3','TNO3','W']
print("K | per var: start err, growth, reset err, amplif (all column sums / column |WRF step change|)")
for K in range(365,414):
    m=cp.air_mass(K)
    we=wq(K,'end'); ws=wq(K,'start'); fe=oq(load(F,K)); fp=oq(load(F,K-1)); wp=wq(K-1,'end'); re=oq(load(R,K))
    out=[]
    for v in V:
        G=np.sum(np.abs(we[v]-ws[v])*m)
        es=np.sum((fp[v]-wp[v])*m)/G; ee=np.sum((fe[v]-we[v])*m)/G; rr=np.sum((re[v]-we[v])*m)/G
        out.append(f"{v}:{es:+.2f}>{ee:+.2f} r{rr:+.2f} a{ee-es-rr:+.2f}")
    print(K,' | '.join(out))
