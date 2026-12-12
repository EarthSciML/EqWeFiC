import json, sys, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # validation/wrfchem-column
import wrfchem_paths as P  # noqa: E402
# usage: order.py tag [tag...]; compares <runs>/<tag>/h<H>/out.json across H (<runs>: wrfchem_paths, WRFCHEM_COLUMN_RUNS)
AB={'Aerosol.r':1e-20,'Aerosol.n':1e-2,'CBMZColumn.HNO3':1.0,'CBMZColumn.HCl':1.0,'CBMZColumn.NH3':1.0,'CBMZColumn.H2SO4':1.0}
def load(f):
    s=json.load(open(f))['states']
    return {k:np.asarray(s[k][-1],float).reshape(-1) for k in AB}
def lev_of(k,n):
    return np.arange(n)%59
for tag in sys.argv[1:]:
    root=Path(P.runs())/tag
    hs=sorted([float(p.name[1:]) for p in root.glob('h*') if (p/'out.json').exists()],reverse=True)
    sol={h:load(root/f'h{h:g}'/'out.json') for h in hs}
    print('==',tag, hs)
    prev=None
    for h1,h2 in zip(hs,hs[1:]):
        a,b=sol[h1],sol[h2]
        tot=[];perlev=np.zeros(59);cnt=np.zeros(59)
        for k in AB:
            sc=AB[k]+1e-4*np.maximum(abs(a[k]),abs(b[k]))
            r=((a[k]-b[k])/sc)**2
            tot.append(r); lv=lev_of(k,len(r))
            np.add.at(perlev,lv,r); np.add.at(cnt,lv,1)
        tot=np.concatenate(tot); d=np.sqrt(tot.mean()); pl=np.sqrt(perlev/cnt)
        msg=f'  d({h1:g},{h2:g}) = {d:.3e}  max-level {pl.max():.2e} (lev {pl.argmax()+1})  median-level {np.median(pl):.2e}'
        if prev is not None:
            msg+=f'  order {np.log2(prev[0]/d):.2f}  median-level order {np.median(np.log2(prev[1]/pl)):.2f}'
        print(msg); prev=(d,pl)
