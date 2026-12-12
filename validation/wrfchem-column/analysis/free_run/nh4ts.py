"""Per-step ammonium error (units of column step change G) in mid-level small sections vs rest, free run(s)."""
import sys, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import stepdata as sd, compare as cp, msrun
case=sys.argv[1]; ods=sys.argv[2:]
mw=msrun.case_mw(case)
print("K | " + " || ".join(f"{o.split('/')[-1]}: mid-small, rest, WRF mid-small NH4 (1e-12 x mass), WRF step chg mid-small/G" for o in ods))
for K in range(364,414):
    W=sd.wrf_state(K,'end',mw); S=sd.wrf_state(K,'start',mw); m=cp.air_mass(K)
    G=np.sum(np.abs(W['r'][:,:,4].sum(1)-S['r'][:,:,4].sum(1))*m)
    row=[]
    for od in ods:
        try: z=np.load(f'{od}/end_{K}.npz')
        except FileNotFoundError: row.append("   -   "); continue
        e=(z['r'][:,:,4]-W['r'][:,:,4])*m[:,None]/G
        ms=e[7:17,:4].sum(); row.append(f"{ms:+.3f} {e.sum()-ms:+.3f} {np.sum(W['r'][7:17,:4,4]*m[7:17,None])*1e12:9.3f} {np.sum((W['r'][7:17,:4,4]-S['r'][7:17,:4,4])*m[7:17,None])/G:+.3f}")
    print(K," || ".join(row))
