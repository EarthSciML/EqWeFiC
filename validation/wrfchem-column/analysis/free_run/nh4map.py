"""Per-level x section map of the free run's ammonium error, time-mean over steps, in units of the column ammonium
step change G (so the map sums to the signed column error)."""
import sys, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import stepdata as sd, compare as cp, msrun
case, od = sys.argv[1], sys.argv[2]
comp = int(sys.argv[3]) if len(sys.argv)>3 else 4
mw=msrun.case_mw(case)
E=[]; GAS=[]
for K in range(364,414):
    try: z=np.load(f'{od}/end_{K}.npz')
    except FileNotFoundError: continue
    W=sd.wrf_state(K,'end',mw); S=sd.wrf_state(K,'start',mw); m=cp.air_mass(K)
    G=np.sum(np.abs(W['r'][:,:,comp].sum(1)-S['r'][:,:,comp].sum(1))*m)
    E.append((z['r'][:,:,comp]-W['r'][:,:,comp])*m[:,None]/G)
    GAS.append((z['gas_NH3']-W['gas']['NH3'])*1e-6*m/G)
E=np.array(E); GAS=np.array(GAS)
M=E.mean(0)
print("steps",len(E),"column signed mean",M.sum().round(3))
print("lev | sections 1..8 (time-mean signed, x100) | lev sum | NH3 gas same units")
for L in range(30):
    print(f"{L+1:3d} |"+" ".join(f"{100*x:+6.2f}" for x in M[L])+f" | {100*M[L].sum():+6.2f} | {100*GAS.mean(0)[L]:+6.2f}")
print("by section all levels:"," ".join(f"{100*x:+6.2f}" for x in M.sum(0)))
print("levels 8-17 sec1-4:",100*M[7:17,:4].sum(),"rest",100*(M.sum()-M[7:17,:4].sum()))
