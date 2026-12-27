#!/usr/bin/env python3
"""Write a runnable EarthSciIntegrator case of a real-data split coupling (couplings/eqweather_real_split_conus36.esm,
or a full-physics stage such as couplings/eqweather_real_wsm6_conus36.esm).

    real_run_case.py <coupling.esm> <run config> <case dir> --out <output dir> [--end T]

The document wires real.exe's wrfinput into the host's geometry through couplings/lib/eqweather_real_host_coupling.esm
(In.<field> -> Host.<param>, and WRFRealInit's padded rdn/fnm/fnp). EarthSciIntegrator's planner cannot take the
geometry that way: it samples every data-fed parameter an operator reads independently per element, at 0.5 to 1.5
times its default (spec/plan.md §5.5.1), and no geometry survives that (a geopotential that is not monotone gives a
negative inverse density and a NaN pressure). This tool writes a copy of the files the document needs in which each
such edge is replaced by the host parameter's default, read from the SAME wrfinput field: a transcription of data,
transposed from the file's (bottom_top, south_north, west_east) to the host's (x, y, lev) and, for the three layer
arrays WRF allocates on the interfaces, padded with WRF's lid value 0 (as wrf_real_init.esm's *_n do). Nothing else
changes; the initial state, the lateral boundaries and every equation still come from the document.

It also points the data sources and the run config's output sinks at absolute paths (the case lives elsewhere), and
sets the run's end (--end, seconds).
"""
import argparse, json, os, shutil, sys
import netCDF4
import numpy as np

HOSTLIB = os.path.join('couplings', 'lib', 'eqweather_real_host_coupling.esm')
STATE = os.path.join('couplings', 'lib', 'eqweather_dry_ideal_split_state.esm')
INPUT = os.path.join('couplings', 'lib', 'wrf_real_input.esm')
RAYLEIGH = os.path.join('components', 'atmospheric_dynamics', 'wrf_arw_3d', 'rayleigh_damping.esm')
H = 'EqWeatherDryIdealSplit'
PADDED = {'Init.rdn_n': 'RDN', 'Init.fnm_n': 'FNM', 'Init.fnp_n': 'FNP'}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('coupling'); ap.add_argument('run_config'); ap.add_argument('case')
    ap.add_argument('--out', required=True, help='directory for the run\'s zarr output')
    ap.add_argument('--end', type=float)
    a = ap.parse_args()
    repo = os.path.dirname(os.path.dirname(os.path.abspath(a.coupling)))
    if os.path.exists(a.case):
        shutil.rmtree(a.case)
    # the component trees the real-data documents mount (the dynamics, and for the full-physics stages WSM6, the
    # column physics, radiation and the land surface), the shared libraries, and the input templates some mounts import
    for d in ['couplings/lib', 'couplings/tests', 'components/atmospheric_dynamics', 'components/atmospheric_radiation',
              'components/land_surface', 'lib']:
        shutil.copytree(os.path.join(repo, d), os.path.join(a.case, d))
    for root, _, files in os.walk(os.path.join(a.case, 'components')):  # leaf tests are not run and are large
        for f in files:
            if not f.endswith('.esm'):
                continue
            q = os.path.join(root, f); c = json.load(open(q))
            for m in c.get('models', {}).values():
                m.pop('tests', None)
            json.dump(c, open(q, 'w'))

    doc = json.load(open(a.coupling))
    # every mount's data paths are relative to the repo's couplings/ directory; the case lives elsewhere
    for m in doc['models'].values():
        for k, v in m.get('url_substitutions', {}).items():
            m['url_substitutions'][k] = os.path.normpath(os.path.join(repo, 'couplings', v))
    subs = doc['models']['In']['url_substitutions']
    json.dump(doc, open(os.path.join(a.case, 'couplings', os.path.basename(a.coupling)), 'w'), indent=1)

    # the In observed -> wrfinput variable it transposes
    inp = json.load(open(os.path.join(repo, INPUT)))['models']['WRFRealInput']
    filevar = {k: v['update']['from']['file_variable'] for k, v in inp['variables'].items() if 'update' in v}
    obs = {}
    for e in inp['equations']:
        r = e['rhs']
        if isinstance(r, dict) and r.get('op') == 'apply_operator':
            obs[e['lhs']] = filevar[r['bindings']['F']]
    nc = netCDF4.Dataset(subs['wrfinput'])

    def field(name):
        x = np.asarray(nc.variables[name][0], dtype=float)   # drop Time
        return x.T                                            # (lev, y, x) -> (x, y, lev)

    lib = json.load(open(os.path.join(a.case, HOSTLIB)))
    st = json.load(open(os.path.join(a.case, STATE)))
    hv = st['models'][H]['variables']
    keep, done = [], []
    for e in lib['coupling']:
        src, dst = e['from'], e['to']
        if not dst.startswith('Host.') or not (src.startswith('In.') or src in PADDED):
            keep.append(e); continue
        p = dst[len('Host.'):]
        if src in PADDED:
            v = np.concatenate([field(PADDED[src]), [0.0]])
        else:
            nm = src[len('In.'):]
            v = field(obs.get(nm, nm))
        want = hv[p].get('shape', [])
        if v.ndim != len(want):
            sys.exit(f'{src} -> {dst}: rank {v.ndim}, the host declares {want}')
        hv[p]['default'] = float(v) if v.ndim == 0 else v.tolist()
        done.append(f'{src} -> {dst} {list(v.shape)}')
    # The Rayleigh layer's sounding heights have a default for its own 8 levels, which another number of levels refuses.
    # A real-data run has that layer off (damp_opt 3 is Damp3's); it still needs heights of its own levels: those of
    # the first column's initial layer means, as module_initialize_ideal.F takes them.
    z_w = (field('PHB') + field('PH'))[0, 0] / 9.81
    hv['z_base']['default'] = heights = (0.5 * (z_w[1:] + z_w[:-1])).tolist()
    ray = os.path.join(a.case, RAYLEIGH)
    damping = json.load(open(ray))
    damping['models']['WRFRayleighDamping']['variables']['z_base']['default'] = heights
    json.dump(damping, open(ray, 'w'))
    lib['coupling'] = keep
    json.dump(lib, open(os.path.join(a.case, HOSTLIB), 'w'), indent=1)
    json.dump(st, open(os.path.join(a.case, STATE), 'w'))

    rc = json.load(open(a.run_config))
    if a.end is not None:
        rc['time']['end'] = a.end
    for s in rc.get('output', {}).get('sinks', []):
        s['path'] = os.path.join(os.path.abspath(a.out), os.path.basename(s['path']))
    json.dump(rc, open(os.path.join(a.case, 'couplings', os.path.basename(a.run_config)), 'w'), indent=2)
    print(f'wrote {a.case}: {len(done)} host parameters from {subs["wrfinput"]}')
    for d in done:
        print('  ' + d)


if __name__ == '__main__':
    main()
