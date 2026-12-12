import sys, numpy as np, os
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import stepdata as sd, msrun
case=P.case('ms364r6')
F=case+'/'+(sys.argv[2] if len(sys.argv)>2 else 'free_mx_w_mix'); R=[case+'/reset_mx_w_mix',case+'/reset_mx_w_mix_b']
L=int(sys.argv[1])-1
mw=msrun.case_mw(case)
def load(d,K):
    for dd in ([d] if isinstance(d,str) else d):
        f=f"{dd}/end_{K}.npz"
        if os.path.exists(f): return np.load(f)
print("relative error at level",L+1,": free start / free end / reset end ; per quantity (1e-5 units)")
for K in range(365,414):
    W=sd.wrf_state(K,'end',mw); WP=sd.wrf_state(K-1,'end',mw); f=load(F,K); p=load(F,K-1); r=load(R,K)
    out=[]
    for nm,get in [('NH3',lambda s,isw: (s['gas']['NH3'] if isw else s['gas_NH3'])[L]),('HNO3',lambda s,isw:(s['gas']['HNO3'] if isw else s['gas_HNO3'])[L]),
                   ('NO3',lambda s,isw: s['r'][L,:,1].sum()),('NH4',lambda s,isw: s['r'][L,:,4].sum()),('SO4',lambda s,isw: s['r'][L,:,0].sum()),('Cl',lambda s,isw: s['r'][L,:,2].sum()),('Na',lambda s,isw: s['r'][L,:,5].sum())]:
        w=get(W,1); out.append(f"{nm} {(get(p,0)-get(WP,1))/get(WP,1)*1e5:+7.2f}/{(get(f,0)-w)/w*1e5:+7.2f}/{(get(r,0)-w)/w*1e5:+7.2f}")
    print(K,' | '.join(out))
