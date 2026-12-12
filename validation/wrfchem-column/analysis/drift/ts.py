import sys, numpy as np, os
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import stepdata as sd, msrun
case=P.case('ms364r6')
F=case+'/'+(sys.argv[3] if len(sys.argv)>3 else 'free_mx_w_mix'); R=[case+'/reset_mx_w_mix',case+'/reset_mx_w_mix_b']
L=int(sys.argv[1])-1; steps=range(*[int(x) for x in sys.argv[2].split(',')])
mw=msrun.case_mw(case)
def load(d,K):
    for dd in ([d] if isinstance(d,str) else d):
        f=f"{dd}/end_{K}.npz"
        if os.path.exists(f): return np.load(f)
print("K | WRF start NH3, WRF end NH3, free end, reset end (ppb) | NO3 S1..S3 (1e-12 mol/mol) WRF start/end free reset | water S1-3 WRF end/free")
for K in steps:
    S=sd.wrf_state(K,'start',mw); W=sd.wrf_state(K,'end',mw); f=load(F,K); r=load(R,K)
    print(K, f"NH3 {S['gas']['NH3'][L]*1e3:.5f} {W['gas']['NH3'][L]*1e3:.5f} {f['gas_NH3'][L]*1e3:.5f} {r['gas_NH3'][L]*1e3:.5f}",
      "| NO3", " ".join(f"{S['r'][L,b,1]*1e12:.4f}/{W['r'][L,b,1]*1e12:.4f}/{f['r'][L,b,1]*1e12:.4f}/{r['r'][L,b,1]*1e12:.4f}" for b in range(3)),
      "| w", " ".join(f"{W['water'][L,b]*1e9:.4f}/{f['water'][L,b]*1e9:.4f}" for b in range(3)))
