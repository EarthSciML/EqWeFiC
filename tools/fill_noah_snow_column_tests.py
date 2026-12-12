#!/usr/bin/env python3
"""Fill the inline tests of couplings/noah_snow_column.esm from the cold-season Noah replays
(data/eqwefic/noah_stage2/cold_in_* inputs, cold_r64t_* = real64 kernels/noah_driver at
ESM_DT = 1e-6 s).

The document mounts the surface driver, whose preamble turns the lowest model level into SFLX's
arguments; the replay supplies SFLX's arguments directly. The driver inputs are therefore chosen
so the preamble returns them: t_air = SFCTMP, qv_air = Q2/(1 - Q2), qgh = Q2SAT/(1 - Q2SAT),
p_sfc = SFCPRS (TH2/SFCTMP)^(cp/R_d) and p_w2 = 2 SFCPRS - p_sfc (so (p_sfc + p_w2)/2 = SFCPRS and
the driver's TH2 = SFCTMP (p_sfc/SFCPRS)^kappa = TH2), albedo_in = 1 - SOLNET/SOLDN,
emiss_in = LWDN/GLW. The previous step's SNOWC, which the driver's ice-saturation blend reads, is not dumped and is
recovered from that blend (prev_snowc). The driver recomputes Q2SAT and DQSDT2 in real64 where
WRF's driver did it in real32.
dt_canopy (WRF's DT, read by EVAPO's canopy cap and as SNOWPACK's sub-step) is the replay's 1e-6 s.
Usage: fill_noah_snow_column_tests.py <noah_snow_column.esm>
"""
import json, sys
D = '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/noah_stage2'
LV, LS = 2.501e6, 2.83e6
RD, CP = 287.0, 7.0 * 287.0 / 2.0
# Tiers (measured at zero tolerance over the nine steps, rel): the potential-evaporation chain
# (PENMAN's delta from the driver's DQSDT2, then SNOPAC's split and q1) <= 5.5e-5 -- the
# full-cover melting step, where the driver's (1 - SNOWC) = 0.02 scaling amplifies the real32
# rounding of the dumped Q2SAT the SNOWC recovery reads; the snow-surface balance (t12, t1, sheat,
# ssoil, ex) <= 5.2e-6; everything not downstream of DQSDT2 <= 2.3e-9.
TOL_ETP = {"rel": 1e-4, "abs": 1e-12}
TOL = {"rel": 1e-5, "abs": 1e-12}
TOL_EXACT = {"rel": 1e-8, "abs": 1e-12}
STEPS = [('A', 101, 'snow accumulating on frozen ground, sub-freezing pack gaining frost (etp < 0, ribb 0.06: no adjustment)'),
         ('A', 1761, 'a melting pack under snowfall, sncovr 0.21, etp > 0'),
         ('A', 2114, 'a cold pack after snowfall stops, etp > 0 small, albedo ageing (snotime1 1020 s)'),
         ('B', 658, 'a deep full-cover pack (sncovr 0.98, DF1 = SNCOND) gaining frost, etp < 0 over a stable surface: the adjustment applies'),
         ('B', 1816, 'a deep full-cover pack melting at midday, skin temperature pinned towards 273.15 K'),
         ('C', 1785, 'a melting pack with sncovr 0.22 and strong evaporation (etp 232 W/m^2)'),
         ('C', 2141, 'a sub-freezing pack gaining frost over a stable sunlit surface (ribb 7.2): the adjustment applies'),
         ('D', 392, 'a thin melting pack (sneqv 4.6e-5 m, sncovr 0.003)'),
         ('D', 553, 'the thinnest pack of the set (sneqv 1.3e-6 m, sncovr 8e-5), within a step of vanishing')]


def load(c, s):
    vi = json.load(open(f'{D}/cold_in_{c}{s}.json'))['vars']
    vo = json.load(open(f'{D}/cold_r64t_{c}{s}.json'))['vars']
    g = lambda v, k: (v[k]['data'][0] if len(v[k]['data']) == 1 else v[k]['data'])
    return (lambda k: g(vi, k)), (lambda k: g(vo, k))


def prev_snowc(I):
    """WRF's SNOWC (the previous step's SNCOVR), which the dump does not carry, recovered from the
    driver's ice-saturation blend: above 273.14 K, Q2SAT = Q2SAT_liq (1 - SNOWC) + Q2SATI SNOWC with
    Q2SAT_liq = QGH/(1 + QGH); in (273, 273.14] K under sunlight, DQSDT2 = DQSDT2_ice (1 - SNOWC);
    elsewhere the driver does not read it."""
    import math
    t, ps, t1 = I('sfctmp'), I('sfcprs'), I('t1')
    e2 = 611.2 * math.exp(6174.0 * (1.0 / 273.15 - 1.0 / t))
    w = 0.622 * e2 / (ps - e2); qi = w / (1.0 + w)
    if I('sneqv') <= 0.0:
        return 0.0
    if t1 > 273.14:
        qw = I('qgh') / (1.0 + I('qgh'))
        return (I('q2sat') - qw) / (qi - qw)
    if t1 > 273.0 and I('soldn') > 10.0:
        return 1.0 - I('dqsdt2') / (qi * 6174.0 / t ** 2)
    return 0.0


def a(var, e, tol=None):
    return {"variable": var, "time": 0.0, "expected": float(e), "tolerance": dict(tol or TOL)}


def main(path):
    doc = json.load(open(path))
    m = doc['models']['NoahSnowColumn']
    tests = []
    for c, s, what in STEPS:
        I, O = load(c, s)
        sfcprs, th2, sfctmp = I('sfcprs'), I('th2'), I('sfctmp')
        p_sfc = sfcprs * (th2 / sfctmp) ** (CP / RD)
        nroot = int(O('nroot')); sld = I('sldpth')
        dt = O('dt')
        po = {"shdfac": I('shdfac'), "soiltyp": float(I('soiltyp')), "vegtyp": float(I('vegtyp')), "slopetyp": float(I('slopetyp')),
              "shdmin": I('shdmin'), "shdmax": I('shdmax'), "tbot": I('tbot'), "z_deep": 8.0, "z_root": float(sum(sld[:nroot])),
              "dt_canopy": dt, "tsk_in": I('t1'), "swdown": I('soldn'), "glw": I('glw'),
              "albedo_in": 1.0 - I('solnet') / I('soldn'), "emiss_in": I('lwdn') / I('glw'),
              "rainbl": I('prcp') * 60.0, "dt_rain": 60.0, "sneqv": I('sneqv'), "snowh": I('snowh'),
              "snoalb": I('snoalb'), "snotime1": I('snotime1'), "ffrozp": I('ffrozp'),
              "t_air": sfctmp, "qv_air": I('q2k') / (1.0 - I('q2k')), "p_sfc": p_sfc, "p_w2": 2.0 * sfcprs - p_sfc,
              "ch": I('ch'), "qgh": I('qgh'), "ribb": I('ribb')}
        ic = {"stc": I('stc'), "smc": I('smc'), "sh2o": I('sh2o'), "cmc": I('cmc')}
        po["snowc"] = prev_snowc(I)
        sn = O('sncovr'); lvs = (1 - sn) * LV + sn * LS
        A = [a("Drv.snow_branch_active", 1.0, {"abs": 0.0, "rel": 0.0}),
             a("Drv.sfcprs", sfcprs, {"rel": 1e-12}), a("Drv.th2", th2, {"rel": 1e-12}),
             a("Cov.sncovr", sn, TOL_EXACT), a("Drv.albedo", O('albedo_out'), TOL_EXACT), a("Drv.emissi", O('emissi_out'), TOL_EXACT),
             a("Drv.z0", O('z0_out'), TOL_EXACT), a("Heat.df1", O('sno_df1'), TOL_EXACT), a("Sno.t12", O('sno_t12')), a("Sno.melting", 1.0 if O('sno_branch') == 2 else 0.0, {"abs": 0.0, "rel": 0.0}),
             a("Heat.t1", O('t1_out')), a("Heat.sheat", O('sheat')), a("Heat.ssoil", O('ssoil')),
             a("Heat.ssoil_pre", O('ssoil_pre'), TOL_EXACT), a("Heat.yy", O('sno_yy'), TOL_EXACT),
             a("Sev.etp_snopac", O('etp') / lvs, TOL_ETP), a("Sev.etanrg", O('sno_etanrg'), TOL_ETP), a("Sev.esnow", O('esnow') / LS, TOL_ETP),
             a("Sev.esnow_rate", O('sno_esnow2') / dt, TOL_ETP), a("Sev.eta_kinematic", O('eta_kinematic'), TOL_ETP), a("Drv.q1", O('q1'), TOL_ETP),
             a("Sev.edir_sflx", O('edir'), TOL_ETP), a("Sev.ec_sflx", O('ec'), TOL_ETP), a("Sno.ex", O('sno_ex_raw'))]
        if O('sno_ex') == O('sno_ex_raw'):
            A.append(a("Sm.prcp1_eff", O('sno_prcp1')))
        if O('snp_called'):
            A += [a("Pack.tsnow", O('snp_tsnow')), a("Pack.tsoil", O('snp_tsoil'), TOL_EXACT), a("Pack.sndens_in", O('snp_sndens_in'), TOL_EXACT)]
        # The frozen-soil hand-off (couplings/lib/noah_column_frozen.esm): HRT's QTOT and TSURF as
        # SNKSRC received them, and whether its interval clamp held the layer (frz_clamp). Measured at
        # zero tolerance: QTOT of layer 1 carries the snow-surface balance through SSOIL (<= 1.8e-7),
        # the deeper layers <= 2.8e-12; TSURF = YY under snow.
        A.append(a("Heat.tsurf", O('frz_tsurf'), TOL))
        for k in range(4):
            if O('frz_called')[k]:
                A.append(dict(a("Heat.qtot", O('frz_qtot')[k], TOL if k == 0 else TOL_EXACT), coords={"soil": k + 1}))
                A.append(dict(a("Frz.phase_active", 0.0 if O('frz_clamp')[k] else 1.0, {"abs": 0.0, "rel": 0.0}), coords={"soil": k + 1}))
        tests.append({"id": f"cold_case{c}_step{s}",
                      "description": f"Reference: WRF 4.8 em_scm_xy COLD-SEASON single-column run (data/eqwefic/noahcold_scm, ctessum-claude/WRF branch earthsciml-instrumented-noahcold), SFLX's arguments at step {s} of case {c} replayed through the real64 (-fdefault-real-8) kernels/noah_driver at ESM_DT = 1e-6 s (noah_stage2/cold_in_{c}{s}.json, cold_r64t_{c}{s}.json): {what}. Expected values are SFLX's outputs (t1, sheat, ssoil, eta_kinematic, q1, albedo, emissi, z0, sncovr, edir, ec, esnow over LSUBS, etp over the blended latent heat) and SNOPAC's publishers (sno_df1, sno_t12, sno_yy, sno_etanrg, sno_esnow2/dt, the pre-limiter sno_ex_raw, sno_prcp1, SNOWPACK's snp_tsnow, snp_tsoil, snp_sndens_in) and the frozen-soil hand-off HRT made to SNKSRC (frz_tsurf, frz_qtot per layer, and the interval clamp frz_clamp as Frz.phase_active, exact). TOLERANCE, three tiers measured at zero tolerance over the nine steps: the driver's preamble recomputes Q2SAT and DQSDT2 in real64 where WRF's driver did it in real32, and the previous step's SNOWC it blends with is recovered from the rounded Q2SAT, so the potential-evaporation chain (SNOPAC's split, the moisture flux, q1) carries up to 5.5e-5 relative (the full-cover melting step, where the (1 - SNOWC) = 0.02 scaling amplifies it; rel 1e-4), the snow-surface balance it feeds up to 5.2e-6 (rel 1e-5), and everything not downstream of DQSDT2 (cover, albedo, emissivity, roughness, DF1, YY, the pre-step flux, SNOWPACK's inputs, QTOT below layer 1) at most 2.3e-9 (rel 1e-8); QTOT of layer 1 follows SSOIL (<= 1.8e-7, rel 1e-5). Fill: tools/fill_noah_snow_column_tests.py.",
                      "parameter_overrides": po, "initial_conditions": ic, "time_span": {"start": 0, "end": 0}, "assertions": A})
    m['tests'] = tests
    open(path, 'w').write(json.dumps(doc, indent=1) + '\n')


if __name__ == '__main__':
    main(sys.argv[1])
