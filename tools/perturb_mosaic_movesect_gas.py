#!/usr/bin/env python3
"""Write a move_sections entry state with NEGATIVE host gases, for the finite-step gas test of
components/aerosol/mosaic/section_moving.esm: move_sections_initial_conform clips every rsub entry of the level at
0 on entry (rsub(l,k,m) = max(0., rsub(l,k,m)), l = 1 .. ltot2), the host gases MOSAIC maps included, and
mapaer_tofrom_host writes those gases back to chem. The chem170 column never hands move_sections a negative gas (no
capture step does), so this edits capture step 364's entry state (ms_rsub_bef; rsub_in set equal to it on the edited
levels, so ESM_MS_DELTA = 1 replays exactly this state). WRF's own move_sections, replayed in real64 on the result,
is the reference.

    perturb_mosaic_movesect_gas.py <dump.json> <out_prefix>
writes <out_prefix>.json (an esm dump with the edited fields) and <out_prefix>.flat (the driver input).

Cases (levels 1-based; gases by their rsub names):
  3   hno3 -1e-15
  5   nh3 -2e-16, hcl -3e-17
  7   so2 -1e-14, h2so4 -1e-20
  9   all sixteen host gases at -(1e-18 to 1.6e-17)
  11  oh -1e-25, ho2 -1e-24, no3 -1e-22 (the radicals; the others of the level as captured)
  13  nh3 exactly 0 and hno3 -0.0
The sections are left as captured.
"""
import json
import sys

import numpy as np

sys.path.insert(0, __file__.rsplit('/', 1)[0])
import esm_dump  # noqa: E402
from fill_mosaic_movesect_tests import GASES, gas_rows  # noqa: E402


def main():
    src, out = sys.argv[1], sys.argv[2]
    d = esm_dump.load(src)
    v = d['vars']
    g = dict(zip(GASES, gas_rows(v)))
    bef = np.array(v['ms_rsub_bef'], dtype=float)
    rin = np.array(v['rsub_in'], dtype=float)
    edits = {3: {'hno3': -1e-15}, 5: {'nh3': -2e-16, 'hcl': -3e-17}, 7: {'so2': -1e-14, 'h2so4': -1e-20},
             9: {s: -1e-18*(i + 1) for i, s in enumerate(GASES)},
             11: {'oh': -1e-25, 'ho2': -1e-24, 'no3': -1e-22}, 13: {'nh3': 0.0, 'hno3': -0.0}}
    for lev, e in edits.items():
        k = lev - 1
        for s, x in e.items():
            bef[g[s], k] = x
        rin[:bef.shape[0], k] = bef[:, k]
    v['ms_rsub_bef'] = bef
    v['rsub_in'] = rin
    v.pop('coag_fink', None)
    esm_dump.to_flat(d, out + '.flat')
    doc = json.load(open(src))
    for name, arr in (('ms_rsub_bef', bef), ('rsub_in', rin)):
        doc['vars'][name]['data'] = [float(x) for x in arr.reshape(-1, order='F')]
        doc['vars'][name]['kind'] = 'real64'
    with open(out + '.json', 'w') as f:
        json.dump(doc, f)


if __name__ == '__main__':
    main()
