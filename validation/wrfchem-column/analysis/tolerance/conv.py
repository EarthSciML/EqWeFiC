import sys, numpy as np
from pathlib import Path
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import wrfchem_paths as P  # noqa: E402
import compare as cp
from msrun import case_mw
case=P.case('ms364r3')
mw=case_mw(case)
new4,new5=P.runs('reset_t4'),P.runs('reset_t5')
old4,old5=case+'/reset_mx_tol1e-4_w',case+'/reset_mx_tol1e-5_w'
def same(a,b):
    fa,fb=Path(a),Path(b)
    if not (fa.exists() and fb.exists()): return 'missing'
    za,zb=np.load(fa),np.load(fb)
    bad=[k for k in za.files if not np.array_equal(za[k].view(np.uint64) if za[k].dtype==np.float64 else za[k], zb[k].view(np.uint64) if zb[k].dtype==np.float64 else zb[k])]
    return 'bit-identical' if not bad else f'differs in {bad[:4]}'
for K in (364,365,366):
    print(f'step {K}: new 1e-4 vs old 1e-4: {same(f"{new4}/end_{K}.npz", f"{old4}/end_{K}.npz")}; new 1e-5 vs old 1e-5: {same(f"{new5}/end_{K}.npz", f"{old5}/end_{K}.npz")}')
    a,b=cp.load_end(new4,K),cp.load_end(new5,K)
    if a is None or b is None: continue
    s,e=cp.wrf_start(K,mw),cp.wrf_end(K,mw); m=cp.air_mass(K)
    row=[]
    for v in cp.GASES+list(cp.AER):
        col=lambda x: float(np.sum(x[v]*m))
        dw=col(e)-col(s)
        row.append(f'{v} {abs(col(a)-col(b))/abs(dw):.1e}')
    print('   |col(1e-4) - col(1e-5)| / |WRF one-step change|: '+', '.join(row))
