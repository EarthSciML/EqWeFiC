#!/usr/bin/env python3
"""How much of one CONUS C2 stage's physics a run reproduces: the stage's effect in WRF, |WRF_new - WRF_prev|,
against the run's error |esm - WRF_new|, per field and time.

    stage_effect.py <zarr store> <wrfinput> <wrfout new> <wrfout prev> <frames> [--md out.md]

<frames> is a comma list of history frame indices common to the run's per-step store and both WRF files (the
per-step references c2ref_*_steps write one frame per 180 s step). The run's coupled states are uncoupled with its
own column mass as tools/compare_real_run.py does. The rms ratio rms(esm - WRF_new) / rms(WRF_new - WRF_prev) is the
fraction of the stage's effect that is error; well below 1 means the stage is reproduced.
"""
import argparse, warnings
import numpy as np
import netCDF4
import zarr

warnings.filterwarnings('ignore')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('store'); ap.add_argument('wrfinput'); ap.add_argument('new'); ap.add_argument('prev')
    ap.add_argument('frames'); ap.add_argument('--md')
    a = ap.parse_args()
    gi = netCDF4.Dataset(a.wrfinput)
    g = lambda n: np.asarray(gi[n][0], float)
    mub = g('MUB'); c1h, c2h = g('C1H'), g('C2H'); msfuy = g('MAPFAC_UY'); msfvx = g('MAPFAC_VX')
    r = zarr.open_group(a.store, mode='r')
    N = netCDF4.Dataset(a.new); P = netCDF4.Dataset(a.prev)
    tr = lambda x: np.moveaxis(np.asarray(x), [0, 1, 2], [2, 1, 0])
    rms = lambda x: np.sqrt(np.mean(x * x))
    lines = ['| t (h) | field | max abs WRF new-prev | rms WRF new-prev | max abs esm-WRF new | rms esm-WRF new | rms ratio |',
             '|---|---|---|---|---|---|---|']
    for t in (int(x) for x in a.frames.split(',')):
        mu = np.asarray(r['mu']['EqWeatherDryIdealSplit.mu'][t]).T
        mut = mub + mu
        mh = c1h[:, None, None] * mut[None] + c2h[:, None, None]
        muu = np.concatenate([mut[:, :1], 0.5 * (mut[:, 1:] + mut[:, :-1]), mut[:, -1:]], axis=1)
        muv = np.concatenate([mut[:1], 0.5 * (mut[1:] + mut[:-1]), mut[-1:]], axis=0)
        E = {'THM': tr(r['mass']['EqWeatherDryIdealSplit.Th'][t]) / mh,
             'QVAPOR': tr(r['mass']['EqWeatherMoistScalars.Q_qv'][t]) / mh,
             'U': tr(r['u']['EqWeatherDryIdealSplit.U'][t]) * msfuy[None] / (c1h[:, None, None] * muu[None] + c2h[:, None, None]),
             'V': tr(r['v']['EqWeatherDryIdealSplit.V'][t]) * msfvx[None] / (c1h[:, None, None] * muv[None] + c2h[:, None, None])}
        for f, e in E.items():
            n = np.asarray(N[f][t], float); p = np.asarray(P[f][t], float)
            d, err = n - p, e - n
            lines.append('| %.2f | %s | %.3g | %.3g | %.3g | %.3g | %.3f |' % (
                t * 180 / 3600, f, np.abs(d).max(), rms(d), np.abs(err).max(), rms(err), rms(err) / max(rms(d), 1e-300)))
    print('\n'.join(lines))
    if a.md:
        open(a.md, 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
