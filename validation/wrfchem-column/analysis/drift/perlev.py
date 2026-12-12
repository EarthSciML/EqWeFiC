import sys, numpy as np, os
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import stepdata as sd, compare as cp, msrun
case=sys.argv[1] if len(sys.argv)>1 else P.case('ms364r6')
F=case+'/'+(sys.argv[2] if len(sys.argv)>2 else 'free_mx_w_mix'); R=[case+'/reset_mx_w_mix',case+'/reset_mx_w_mix_b']
steps=[int(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else range(365,373)
mw=msrun.case_mw(case)
def load(d,K):
    for dd in ([d] if isinstance(d,str) else d):
        f=f"{dd}/end_{K}.npz"
        if os.path.exists(f): return np.load(f)
def st(z):
    gas={k[4:]:z[k] for k in z.files if k.startswith('gas_')}; return gas,z['r'],(z['water'] if 'water' in z.files else None)
for K in steps:
    m=cp.air_mass(K)
    W=sd.wrf_state(K,'end',mw); S=sd.wrf_state(K,'start',mw); WP=sd.wrf_state(K-1,'end',mw)
    fg,fr,fw=st(load(F,K)); pg,pr,pw=st(load(F,K-1)); rg,rr,rw=st(load(R,K))
    G=np.sum(np.abs(W['gas']['NH3']-S['gas']['NH3'])*m)*1e-6
    es=(pg['NH3']-WP['gas']['NH3'])*1e-6*m/G; ee=(fg['NH3']-W['gas']['NH3'])*1e-6*m/G; re=(rg['NH3']-W['gas']['NH3'])*1e-6*m/G
    a=ee-es-re
    idx=np.argsort(-np.abs(a))[:5]
    print(f"step {K} NH3: top levels by amplification:", ", ".join(f"L{i+1} s{es[i]:+.3f} e{ee[i]:+.3f} r{re[i]:+.3f} a{a[i]:+.3f} stepchg{(W['gas']['NH3'][i]-S['gas']['NH3'][i])*1e-6*m[i]/G:+.3f}" for i in idx))
    GN=np.sum(np.abs(W['r'][:,:,1].sum(1)-S['r'][:,:,1].sum(1))*m)
    es=(pr[:,:,1]-WP['r'][:,:,1])*m[:,None]/GN; ee=(fr[:,:,1]-W['r'][:,:,1])*m[:,None]/GN; re=(rr[:,:,1]-W['r'][:,:,1])*m[:,None]/GN
    a=ee-es-re; fl=np.argsort(-np.abs(a).ravel())[:6]
    print(f"   NO3 top lev/sec:", ", ".join(f"L{i//8+1}S{i%8+1} s{es.ravel()[i]:+.3f} e{ee.ravel()[i]:+.3f} r{re.ravel()[i]:+.3f} a{a.ravel()[i]:+.3f}" for i in fl))
