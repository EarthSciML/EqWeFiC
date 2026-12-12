"""Python transcription of WRF-Chem MOSAIC form_electrolytes(jp) (chem/module_mosaic_therm.F 10692-10836, WRF v4.8.0),
with its electrolytes_to_ions. Used by tools/fill_substep_form_electrolytes_tests.py to form the expected values of
couplings/eqatmchem_scm_aerosol.esm's form_electrolytes coupling test at a state WRF never visited. Checked there against
every PH0 -> PH2 record of data/eqwefic/chem170_full/mosaic/astem_ph363.tape.gz (616 records): jsolid on the
totals of all-solid sections and jtotal on the others reproduce WRF's ions to 1.8e-16 and electrolytes to 2.5e-15 of
the section's scale, gases to 1.2e-10; jliquid on the liquid ions of liquid and route-4 mixed sections to 3.6e-14.

    o, gas, E, xt = form_electrolytes(jp, ions, gas)
ions: so4 no3 cl nh4 msa co3 na ca (aer(:, jp)); gas: h2so4 hno3 hcl nh3 msa; E[1..22]: electrolyte(:, jp).
"""
import numpy as np
JS, JL, JT = 1, 2, 3
XT_SPLIT = float(np.float32(1.9999))
SO4TINY = float(np.float32(1e-15))
# ions vector: so4 no3 cl nh4 msa co3 na ca
def form_electrolytes(jp, ions, gas):
    a = [max(0.0, x) for x in ions[:8]]
    so4, no3, cl, nh4, msa, co3, na, ca = a
    gas = list(gas)  # h2so4 hno3 hcl nh3 msa
    E = [0.0]*23
    if so4 + msa > 0: xt = (nh4 + na + 2*ca)/(so4 + 0.5*msa)
    else: xt = -1.0
    s = dict(so4=so4, no3=no3, cl=cl, nh4=nh4, msa=msa, co3=co3, na=na, ca=ca)
    aer = dict(s)  # aer(:,jp) after clipping
    def pair(e, i1, f1, i2, f2):
        # electrolyte = min(store(i1)*f1, store(i2)*f2) where f are 1 or 0.5
        v = min(s[i1]*f1, s[i2]*f2); E[e] = v
        s[i1] = max(0.0, s[i1] - v/f1); s[i2] = max(0.0, s[i2] - v/f2)
    caso4 = lambda: pair(21, 'ca', 1, 'so4', 1)
    camsa2 = lambda: pair(15, 'ca', 1, 'msa', 0.5)
    na2so4 = lambda: pair(7, 'na', 0.5, 'so4', 1)
    namsa = lambda: pair(10, 'na', 1, 'msa', 1)
    cano3 = lambda: pair(13, 'ca', 1, 'no3', 0.5)
    nano3 = lambda: pair(11, 'na', 1, 'no3', 1)
    cacl2 = lambda: pair(14, 'ca', 1, 'cl', 0.5)
    nh4so4 = lambda: pair(1, 'nh4', 0.5, 'so4', 1)
    nh4msa = lambda: pair(4, 'nh4', 1, 'msa', 1)
    nh4no3 = lambda: pair(5, 'nh4', 1, 'no3', 1)
    nh4cl = lambda: pair(6, 'nh4', 1, 'cl', 1)
    nh4hso4 = lambda: pair(3, 'nh4', 1, 'so4', 1)
    nahso4 = lambda: pair(9, 'na', 1, 'so4', 1)
    def formmsa(): E[17] = max(0.0, s['msa']); s['msa'] = 0.0
    def nacl():
        E[12] = s['na']; s['na'] = 0.0; s['cl'] = s['cl'] - E[12]
        if s['cl'] < 0:
            aer['cl'] = aer['cl'] - s['cl']
            gas[2] = gas[2] + s['cl']; gas[2] = max(0.0, gas[2]); s['cl'] = 0.0
        s['cl'] = max(0.0, s['cl'])
    def caco3():
        if jp in (JT, JS):
            E[22] = s['ca']; aer['co3'] = E[22]; s['ca'] = 0.0; s['co3'] = 0.0
    def tail():
        if jp == JS:
            for ion, gi in (('no3', 1), ('cl', 2)):
                v = max(0.0, s[ion]); gas[gi] += v; aer[ion] = max(0.0, aer[ion]-v); s[ion] = 0.0
        else:
            E[18] = max(0.0, s['no3']); s['no3'] = 0.0
            E[19] = max(0.0, s['cl']); s['cl'] = 0.0
        v = max(0.0, s['nh4']); gas[3] += v; aer['nh4'] = max(0.0, aer['nh4']-v); s['nh4'] = 0.0
    if xt >= XT_SPLIT or xt < 0:
        caso4(); camsa2(); na2so4(); namsa(); cano3(); nano3(); nacl(); cacl2(); caco3()
        nh4so4(); nh4msa(); nh4no3(); nh4cl(); formmsa(); tail()
    else:
        caso4(); camsa2(); namsa(); nh4msa(); formmsa()
        if s['so4'] != 0.0:
            xtp = (s['na'] + s['nh4'])/s['so4']; xnap = 0.5*s['na']/s['so4'] + 1.0
            if xtp >= xnap:
                na2so4(); xnh4 = s['nh4']/s['so4'] if s['so4'] > SO4TINY else 0.0
                if xnh4 >= 1.5:
                    E[1] = max(0.0, 2*s['nh4']-3*s['so4']); E[2] = max(0.0, 2*s['so4']-s['nh4'])
                else:
                    E[2] = max(0.0, s['nh4']-s['so4']); E[3] = max(0.0, 3*s['so4']-2*s['nh4'])
                s['nh4'] = 0.0; s['so4'] = 0.0
            elif xtp >= 1.0:
                nh4hso4()
                E[7] = max(0.0, s['na']-s['so4']); E[9] = max(0.0, 2*s['so4']-s['na']); s['na'] = 0.0; s['so4'] = 0.0
            else:
                nahso4(); nh4hso4(); E[16] = max(0.0, s['so4']); s['so4'] = 0.0
        tail()
    # electrolytes_to_ions
    o = [0.0]*8
    o[0] = E[21]+E[7]+2*E[8]+E[9]+E[1]+2*E[2]+E[3]+E[16]
    o[1] = E[11]+2*E[13]+E[5]+E[18]
    o[2] = E[12]+2*E[14]+E[6]+E[19]
    o[4] = E[4]+E[10]+2*E[15]+E[17]
    o[5] = E[22]
    o[7] = E[21]+E[13]+E[14]+E[22]+E[15]
    o[6] = E[11]+E[12]+2*E[7]+3*E[8]+E[9]+E[10]
    o[3] = E[5]+E[6]+2*E[1]+3*E[2]+E[3]+E[4]
    return o, gas, E, xt
