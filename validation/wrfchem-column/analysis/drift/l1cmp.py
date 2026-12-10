import sys,numpy as np,os
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import stepdata as sd, msrun
B=P.get('cases') + '/'
mw=msrun.case_mw(B+'ms364r6')
K=int(sys.argv[1])
runs={'r6':B+f'ms364r6/reset_mx_w_mix/end_{K}.npz','r6b':B+f'ms364r6/reset_mx_w_mix_b/end_{K}.npz','grow':B+f'ms364r7/chk_grow_{K}/end_{K}.npz','grow+water':B+f'ms364r7w/chk_grow_{K}/end_{K}.npz'}
W=sd.wrf_state(K,'end',mw)
for k,f in runs.items():
    if not os.path.exists(f): continue
    z=np.load(f)
    for L in [0,2,9]:
        e=(z['r'][L,:,7]-W['r'][L,:,7])/W['r'][L,:,7]*1e5; en=(z['n'][L]-W['n'][L])/W['n'][L]*1e5
        print(f"{k:11s} L{L+1} OIN rel err 1e-5:", ' '.join(f'{x:+8.2f}' for x in e), '| num', ' '.join(f'{x:+7.1f}' for x in en[:3]), f'{en[7]:+.1f}')
