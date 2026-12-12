"""Section 3/4 dry-volume share against WRF-Chem's end of step, levels 8-17, for one-step reset outputs."""
import sys, numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[1]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import stepdata as sd, msrun
case = sys.argv[1]; K = int(sys.argv[2]); dirs = sys.argv[3:]
mw = msrun.case_mw(case)
w = sd.wrf_state(K, 'end', mw)['r']
comps = [0, 1, 2, 4]  # SO4 NO3 Cl NH4
def tot(r):  # summed main ions per section, mol/mol
    return r[:, :, comps].sum(2)
W = tot(w)
print("level | WRF sec3 sec4 | " + " | ".join(f"{d.split('/')[-2]}/{d.split('/')[-1]} rel err sec3 sec4" for d in dirs))
for L in range(8, 18):
    row = [f"{L}", f"{W[L-1,2]:.3e} {W[L-1,3]:.3e}"]
    for d in dirs:
        r = np.load(f"{d}/end_{K}.npz")["r"]; O = tot(r)
        row.append(f"{(O[L-1,2]-W[L-1,2])/W[L-1,2]:+.2e} {(O[L-1,3]-W[L-1,3])/W[L-1,3]:+.2e}")
    print(" | ".join(row))
