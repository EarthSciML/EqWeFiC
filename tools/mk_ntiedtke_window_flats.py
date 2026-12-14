#!/usr/bin/env python3
"""Write ntiedtke_driver input flats for the columns of one window of couplings/ntiedtke_conus36_window.esm, as
cu_ntiedtke_pre_run builds them (kernel top-down order) from the same history-frame-0 reconstruction that
tools/mk_ntiedtke_window_test.py uses, plus WRF's expected values.

usage: mk_ntiedtke_window_flats.py <i0> <j0> <name>       (in the output directory)
       mk_ntiedtke_window_flats.py 101 11 southeast; mk_ntiedtke_window_flats.py 101 66 northeast

Then replay each through the real64 kernel driver (data/eqwefic/notes/ntiedtke_s5_tapes.md, built as there into
data/eqwefic/ntiedtke_s5/conus_win/build_plain) and keep the dump as <name>_kernel.json in
data/eqwefic/ntiedtke_s5/conus_win, where mk_ntiedtke_window_test.py reads it:
    build_plain/ntiedtke_driver <name>.flat <name>_kernel.json
Only extracts numbers.
"""
import sys, numpy as np, netCDF4
RUN = '/projects/illinois/eng/cee/ctessum/ctessum/data/eqwefic/conus36/wrf/c2ref_full_steps/wrfout_d01_2012-06-25_00:00:00'
G, RD, CP, T0, P1000, RV = 9.81, 287.0, 1004.5, 300.0, 1.0e5, 461.6
nc = netCDF4.Dataset(RUN); f = lambda n, t=0: np.asarray(nc[n][t], float)
U, V = f('U'), f('V'); u = 0.5 * (U[:, :, 1:] + U[:, :, :-1]); v = 0.5 * (V[:, 1:, :] + V[:, :-1, :])
p = f('P') + f('PB'); pi = (p / P1000) ** (RD / CP); qv = f('QVAPOR')
t = (f('THM') + T0) / (1 + RV / RD * qv) * pi
alt = (RD / P1000) * (f('THM') + T0) * (p / P1000) ** (-(CP - RD) / CP); rho = (1 + qv) / alt
zw = (f('PH') + f('PHB')) / G; dz = zw[1:] - zw[:-1]
c1h, c2h, dnw = f('C1H'), f('C2H'), f('DNW'); nl = c1h.shape[0]; mut0 = f('MU') + f('MUB')
qtot = sum(f(n) for n in ('QVAPOR', 'QCLOUD', 'QRAIN', 'QICE', 'QSNOW', 'QGRAUP'))
pw = np.empty((nl + 1,) + mut0.shape); pw[nl] = float(nc['P_TOP'][0])
for k in range(nl - 1, -1, -1):
    pw[k] = pw[k + 1] - (1 + qtot[k]) * (c1h[k] * mut0 + c2h[k]) * dnw[k]
ph = 0.5 * (pw[1:] + pw[:-1]); W = f('W')
i0, j0, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
cols = [(i, j) for j in range(j0, j0 + 6) for i in range(i0, i0 + 8)]
im = len(cols)
def col(a): return np.array([a[:, j, i] for i, j in cols])          # (im, k) bottom-up
zi = np.concatenate([np.zeros((im, 1)), np.cumsum(col(dz), axis=1)], axis=1)
zl = 0.5 * (zi[:, 1:] + zi[:, :-1])
omg = -0.5 * G * col(rho) * (col(W)[:, :-1] + col(W)[:, 1:])
K = lambda a: a[:, ::-1]
out = open(f'{tag}.flat', 'w')
def w(n, typ, a):
    a = np.asarray(a); out.write(f"{n} {typ} {a.ndim} {' '.join(map(str, a.shape))}\n")
    out.write(' '.join(repr(int(x)) if typ == 'int' else repr(float(x)) for x in a.flatten(order='F')) + '\n')
for n, val in [('its', 1), ('ite', im), ('kts', 1), ('kte', nl), ('im', im), ('kx', nl), ('kx1', nl + 1)]: w(n, 'int', val)
for n, val in [('delt', 180.0), ('cp', CP), ('rd', RD), ('rv', RV), ('xlv', 2.5e6), ('xls', 2.85e6), ('xlf', 3.5e5), ('grav', G)]: w(n, 'real', val)
xl = np.array([f('XLAND')[j, i] for i, j in cols])
w('slimsk', 'int', np.abs(xl - 2).astype(int)); w('dx', 'real', np.full(im, 36000.0))
w('hfx', 'real', [f('HFX', 1)[j, i] for i, j in cols]); w('qfx', 'real', [f('QFX', 1)[j, i] for i, j in cols])
for n, a in [('pu', col(u)), ('pv', col(v)), ('pt', col(t)), ('pqv', col(qv)), ('pqc', col(f('QCLOUD'))), ('pqi', col(f('QICE'))),
             ('pqvf', np.zeros((im, nl))), ('ptf', np.zeros((im, nl))), ('poz', zl), ('pomg', omg), ('pap', col(ph)), ('pi3d', col(pi))]:
    w(n, 'real', K(a) if n != 'pi3d' else a)
w('pzz', 'real', K(zi)); w('paph', 'real', K(col(pw)))
out.close()
# WRF expected, bottom-up per column
mut1 = f('MU', 1) + f('MUB', 1)
m0 = c1h[:, None, None] * mut0 + c2h[:, None, None]; m1 = c1h[:, None, None] * mut1 + c2h[:, None, None]
np.savez(f'{tag}_wrf.npz', **{n: col(f(n.upper(), 1) * m1 / m0) for n in ['rthcuten', 'rqvcuten', 'rqccuten', 'rqicuten', 'rucuten', 'rvcuten']},
         raincv=np.array([f('RAINCV', 1)[j, i] for i, j in cols]))
print(tag, im)
