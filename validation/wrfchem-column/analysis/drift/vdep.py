import sys,numpy as np
from pathlib import Path as _Path
_TOP = _Path(__file__).resolve().parents[2]  # validation/wrfchem-column
sys.path[:0] = [str(_TOP / "multistep"), str(_TOP)]
import stepdata as sd
def vdep(dd, wscale=None, wabs=None):
    rs=np.asarray(dd['rsub'],float); mp=np.asarray(dd['massptr_aer']).reshape(10,-1,order='F')-1
    wp=np.asarray(dd['waterptr_aer'])-1; npt=np.asarray(dd['numptr_aer'])-1
    mw=np.asarray(dd['mw_aer'],float); de=np.asarray(dd['dens_aer'],float)
    temp=float(rs[int(dd['ktemp'])-1]); airdens=float(dd['cairclm'])*28.966
    kv=(1.8325e-4*(416.16/(temp+120.0))*((temp/296.16)**1.5))/airdens
    fp=7.39758e-4*kv/np.sqrt(temp); ust=float(dd['ust'])*100; ra=float(dd['aer_res'])*0.01
    out=[]
    for n in range(8):
        dm=rs[mp[:,n]]*mw; drymass=dm.sum(); dryvol=(dm/de).sum()
        w=rs[wp[n]]
        if wscale is not None: w=w*wscale[n]
        if wabs is not None: w=wabs[n]
        wm=w*float(dd['mw_water_aer']); wetmass=drymass+wm; wetvol=dryvol+wm/float(dd['dens_water_aer'])
        rn=rs[npt[n]]
        drydens=drymass/dryvol; wetdens=wetmass/wetvol
        vlo=np.asarray(dd['volumlo_sect'])[n]; vhi=np.asarray(dd['volumhi_sect'])[n]
        if rn>=dryvol/vlo: drydp=np.asarray(dd['dlo_sect'])[n]
        elif rn<=dryvol/vhi: drydp=np.asarray(dd['dhi_sect'])[n]
        else: drydp=(dryvol/(np.pi/6*rn))**(1/3)
        f=max(1.0,min((wetvol/dryvol)**(1/3),10)); dg=drydp*f
        g=980.616; kn=2*fp/dg*1.246
        vs=g*wetdens*dg*dg/(18*kv*airdens)*(1+kn)
        D=1.3807e-16*temp/(3*np.pi*kv*airdens*dg)*(1+kn)
        sc=kv/D; st=ust*ust*vs/(g*kv)
        duma=sc**(-0.66666666)+10.**(-3./max(0.03,st)); rd=1/max(duma*ust,1e-20)
        dum=ra+rd+ra*rd*vs; out.append((vs+1/dum)*0.01)
    return np.array(out)
if __name__=='__main__':
    for K in [364,380]:
        dd=sd.dump('mosaic_drydep',K-2)
        print(K,'WRF vdep ',np.asarray(dd['vdep_aer']))
        print(K,'port     ',vdep(dd))
        rs=np.asarray(dd['rsub']); 
        for s in [1.5,2.0,5.0]:
            print(K,f'water x{s}',vdep(dd,wscale=[s]*8)/np.asarray(dd['vdep_aer'])-1)
