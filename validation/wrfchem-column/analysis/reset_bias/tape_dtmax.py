"""Recompute WRF-Chem's first ASTEM sub-step at each level from the ASTEM tape's own flux records under two rules:
 therm: module_mosaic_therm.F (the routine chem_opt 170 runs): h_sub_max = 100 s, h_gas_l = alpha / sum |phi_l| kg
 astem2: module_mosaic_astem.F (MOSAIC-2 box code, not used by chem_opt 170): h_sub_max = dtchem/5,
         h_gas_l = alpha / max(sum over condensing, sum over evaporating)
and compare with the tape's actual sub-step length (t_old at sub-step 2).

usage: tape_dtmax.py <astem.tape>   (an ASTEM tape, ESM_ASTEM_TAPE of an instrumented chem_opt = 170 build; the
tape's step is ncorecnt = ktau - 1: "363" is the chemistry step 364 of the comparison)"""
import sys, collections
tape = sys.argv[1]
kg = collections.defaultdict(dict); fxo = collections.defaultdict(dict); svt = {}; dtchem = {}
for line in open(tape):
    q = line.split(); t = q[0]
    if t not in ("AIN", "BIN", "FXO", "SVT"): continue
    st, lev, sub, b = map(int, q[1:5]); v = [float(x) for x in q[5:]]
    if t == "AIN": dtchem[(st, lev)] = v[0]
    elif t == "BIN": kg[(st, lev)][b] = v[7:12]
    elif t == "FXO" and sub == 1: fxo[(st, lev)][b] = v
    elif t == "SVT": svt[(st, lev, sub)] = v
ALPHA = 0.05
print("step lev  tape_h  therm_h  astem2_h")
worst = 0.0
for key in sorted(fxo):
    st, lev = key
    gas = svt[(st, lev, 1)][1:6]
    dt = dtchem[key]
    def rule(cap, split):
        hs = 2e16; hl = 2e16
        for iv in range(1, 5):  # Fortran iv = 2..ngas_ioa
            sf = sum(r[19 + iv] for r in fxo[key].values() if r[19 + iv] > 0)
            if sf > 0: hs = min(hs, 0.1 * gas[iv] / sf)
            terms = [(r[39 + iv], abs(r[39 + iv]) * kg[key][b][iv]) for b, r in fxo[key].items() if r[49 + iv] == 1]
            if split:
                s = max(sum(x for p, x in terms if p > 0), sum(x for p, x in terms if p <= 0))
            else:
                s = sum(x for p, x in terms)
            if s > 0: hl = min(hl, ALPHA / s)
        return min(dt, min(hs, hl, cap))
    th = rule(100.0, False); a2 = rule(dt / 5, True)
    nxt = svt.get((st, lev, 2)); tape_h = nxt[0] if nxt else dt
    if nxt: worst = max(worst, abs(th - tape_h) / tape_h)
    print(f"{st} {lev:3d} {tape_h:8.4f} {th:8.4f} {a2:8.4f}")
print("max relative difference therm rule vs tape (levels with >1 sub-step):", worst)
