#!/usr/bin/env python3
"""Write a Dudhia shortwave (SWRAD) input dump for ONE column of a WRF history frame, in the format of
the fork's module_esm_dump (dumps/sw/*.json), so kernels/sw_driver can replay it and tools/fill_tests.py
can fill a dudhia_sw.esm test from the replay.

    make_sw_column_dump.py <wrfout> <time index> <j> <i> <julian> <gmt> <template dump> <out.json> [note] [coszen index]

The column's SWRAD arguments are rebuilt from the history the way WRF's phy_prep builds them from the
state at <time index>: theta = T + 300 (history T is the dry perturbation theta), p = P + PB, pi = (p/p0)^(R/cp),
t = theta pi, the dry density from the moist equation of state p = rho_d R_d T (1 + Rv/Rd qv) and
rho = rho_d (1 + qv) (phy_prep's rho = (1 + qv)/alt), dz8w from the geopotential PH + PHB. ALBEDO is the frame's own. COSZEN is
read from [coszen index] (default the same frame): the history's COSZEN changes only at a radiation call,
so the value a call at the frame's time used is in the NEXT frame. The scalars (constants, icloud, cssca) come from the template dump; solcon
and declin are radconst's at the given julian (0-based day of year plus gmt/24). The tile holds two
copies of the column (its = 1, ite = 2), as the other sw dumps do. Writes inputs only: the driver
computes every output.
"""
import json, math, sys
import numpy as np
import netCDF4


def main():
    wrfout, n, j, i, julian, gmt, tmpl, out = sys.argv[1:9]
    note = sys.argv[9] if len(sys.argv) > 9 else ''
    nz_cos = int(sys.argv[10]) if len(sys.argv) > 10 else int(n)
    n, j, i, julian, gmt = int(n), int(j), int(i), float(julian), float(gmt)
    nc = netCDF4.Dataset(wrfout)
    col = lambda v: np.asarray(nc.variables[v][n][:, j, i], dtype=float)
    sfc = lambda v: float(nc.variables[v][n][j, i])
    T = json.load(open(tmpl))
    sv = T['vars']
    s = lambda k: sv[k]['data'][0]
    rd, cp, g = s('r'), s('cp'), s('g')
    rv, p0 = 461.6, 1.0e5
    p = col('P') + col('PB')
    qv = col('QVAPOR')
    th = col('T') + 300.0
    pi = (p / p0) ** (rd / cp)
    t = th * pi
    rho = p / (rd * t * (1.0 + rv / rd * qv)) * (1.0 + qv)
    ph = col('PH') + col('PHB')
    dz = np.diff(ph) / g
    nz = len(p)
    degrad = s('degrad')
    sxlong = (360. / 365.) * (julian - 80. if julian >= 80. else julian + 285.) * degrad
    declin = math.asin(math.sin(23.5 * degrad) * math.sin(sxlong))
    rjul = julian * 360. / 365. * degrad
    solcon = 1370. * (1.000110 + 0.034221 * math.cos(rjul) + 0.001280 * math.sin(rjul)
                      + 0.000719 * math.cos(2 * rjul) + 0.000077 * math.sin(2 * rjul))
    V = {}
    def put(k, v, shape=None):
        V[k] = {"kind": "real64", "shape": shape or [], "data": np.asarray(v, dtype=float).ravel(order='F').tolist()}
    for k in ['dt', 'r', 'cp', 'g', 'ghg_input', 'radfrq', 'icloud', 'degrad', 'warm_rain', 'cssca',
              'f_qv', 'f_qc', 'f_qr', 'f_qi', 'f_qs', 'f_qg']:
        V[k] = sv[k]
    V['j'] = {"kind": "int", "shape": [], "data": [1]}
    for k, v in [('its', 1), ('ite', 2), ('kts', 1), ('kte', nz), ('kms', 1), ('kme', nz + 1), ('julday', int(julian) + 1)]:
        V[k] = {"kind": "int", "shape": [], "data": [v]}
    for k, v in [('gmt', gmt), ('xtime', (julian - int(julian)) * 1440.0), ('declin', declin), ('solcon', solcon),
                 ('julian', julian)]:
        V[k] = {"kind": "real64", "shape": [], "data": [v]}
    two = lambda x: np.stack([x, x])  # (ite, k) Fortran order: the column twice
    for k, v in [('xlat', sfc('XLAT')), ('xlong', sfc('XLONG')), ('albedo', sfc('ALBEDO')),
                 ('coszen', float(nc.variables['COSZEN'][nz_cos][j, i])), ('obscur', 0.0)]:
        put(k, [v, v], [2])
    for k, v in [('t3d', t), ('p3d', p), ('pi3d', pi), ('rho_phy', rho), ('dz8w', dz), ('qv3d', qv),
                 ('qc3d', col('QCLOUD')), ('qr3d', col('QRAIN')), ('qi3d', col('QICE')), ('qs3d', col('QSNOW')),
                 ('qg3d', col('QGRAUP'))]:
        put(k, two(v), [2, nz])
    json.dump({"scheme": "sw", "call": f"{wrfout.split('/')[-2]}_{n}_{j}_{i}", "vars": V, "synthetic": note},
              open(out, 'w'))


if __name__ == '__main__':
    main()
