#!/usr/bin/env python3
"""Write a PERTURBED move_sections entry state for the FINITE-STEP tests of
components/aerosol/mosaic/section_moving.esm: the branches of WRF's own
move_sections that the chem170 column never takes at a whole step's growth (its
sections keep their means in their own section; only iforce_movecenter 0, 21,
22 and 23 occur at the 16 capture steps).  Starting from one capture step, this
edits move_sections' entry state (ms_rsub_bef, the post-growth rsub; rsub_in is
set equal to it, so ESM_MS_DELTA = 1 replays exactly this state) and the pre/
after-growth dry mass and density (ms_grow) of chosen sections of chosen levels.
WRF's own move_sections, replayed in real64 on the result, is the reference.

    perturb_mosaic_movesect_finite.py <dump.json> <out_prefix>
writes <out_prefix>.json (an esm dump with the edited fields) and
<out_prefix>.flat (the driver input).

Cases (levels 1-based; sections 2-4 unless stated; "at x" puts the pre-growth
mean at vlo + x (vhi - vlo); "grows by f" makes the after-growth dry volume f
times the pre-growth one at the same density):
  1  at 0.9, grows by 1.3: the mean moves into the next section
  2  at 0.5, grows by 10: the mean moves two to three sections up
  3  at 0.1, grows by 0.5: the mean moves into the section below
  4  section 8 at 0.9 grows by 2 (past the top of the size range) and
     section 1 at 0.1 grows by 0.3 (past the bottom)
  5  after-growth dry density -1 (MOSAIC's no_aerosol) with a dry mass above
     smallmassaa: the initial conform recomputes mass and volume from the
     components, conforms the number and zeroes the water
  6  every section of the level, every row (number included) scaled to a dry
     mass of 1e-31 g/mol, after-growth density -1: empty sections (number from
     the centre volume at densdefault); the whole level is small, so the
     tests' level-wide tolerance sees densdefault
  7  at 0.85 (upper-third triangle), grows by 1.2
  8  at 0.2 (lower-third triangle), grows by 1.6
  9  at 0.6, grows by 0.7
 10  sections 5-7 at 0.95, grows by 1.05
 11  pre-growth dry density -1, grows by 2: moved whole to the mean's section
 12  at 0.5, grows by 1.01, with negative rsub entries (nitrate -1e-15, water
     -1e-20 mol/mol), which move_sections clips to 0 at its entry
 13  at 0.995, grows by 1.1: the pre-growth mean within 1% of the section's
     upper edge (moved whole to the after-growth mean's section)
 14  at 0.005, grows by 0.9: within 1% of the lower edge (likewise)
 15  at 0.5, grows by 1 + (1, 2, 3) machine epsilon: the pulled-back upper cut
     falls a rounding error inside the support, so the share left in the
     section is 1 to rounding (everything stays when it rounds to 1)
 16  at 0.5, grows by 1 - (1, 2, 3) machine epsilon / 2: the same at the lower
     cut
 17  at 0.985, grows by 1.01: just outside the 1% edge band (split)
 18  at 1/3 + 5e-5, grows by 1.3: just outside the lower-third tolerance
     (the 1e-4 in 1.0001; the full linear density). Inside the tolerance the
     triangle's support reaches past the section edge and is clipped to it,
     which is the full linear density again, so the tolerance changes nothing
     but rounding
 19  at 2/3 - 5e-5, grows by 1.3: just outside the upper-third tolerance
 20  every section of the level scaled (number included) to a dry mass of
     1.2e-30 g/mol: above smallmassbb, but a dry volume below 1e-30, so empty by
     the volume test (min(mass, volume) <= smallmassbb in WRF-Chem)
 21  every section of the level scaled to a dry mass of 1e-25 g/mol (below
     smallmassaa, above smallmassbb); sections 2-4 at 0.9 grow by 1.3:
     unusable after growth and pre-growth (moved whole)
"""
import json
import sys

import numpy as np

sys.path.insert(0, __file__.rsplit('/', 1)[0])
import esm_dump  # noqa: E402


def main():
    src, out = sys.argv[1], sys.argv[2]
    d = esm_dump.load(src)
    v = d['vars']
    npt = np.asarray(v['numptr_aer']) - 1
    wpt = np.asarray(v['waterptr_aer']) - 1
    hpt = np.asarray(v['hyswptr_aer']) - 1
    nc_ = int(v['ncomp_plustracer_aer']); nb_ = int(v['nsize_aer'])
    mpt = np.asarray(v['massptr_aer']).reshape(nc_, nb_, order='F') - 1
    vlo = np.asarray(v['volumlo_sect'], dtype=float)
    vhi = np.asarray(v['volumhi_sect'], dtype=float)
    bef = np.array(v['ms_rsub_bef'], dtype=float)
    rin = np.array(v['rsub_in'], dtype=float)
    grow = np.array(v['ms_grow'], dtype=float)

    def case(k, j, at, f):
        vpre = grow[0, j, k]/grow[1, j, k]
        bef[npt[j], k] = vpre/(vlo[j] + at*(vhi[j] - vlo[j]))
        grow[2, j, k] = grow[0, j, k]*f
        grow[3, j, k] = grow[1, j, k]

    mid = (1, 2, 3)
    for j in mid:
        case(0, j, 0.9, 1.3)
        case(1, j, 0.5, 10.0)
        case(2, j, 0.1, 0.5)
        case(4, j, 0.5, 1.001); grow[3, j, 4] = -1.0
        case(6, j, 0.85, 1.2)
        case(7, j, 0.2, 1.6)
        case(8, j, 0.6, 0.7)
        case(10, j, 0.5, 2.0); grow[1, j, 10] = -1.0
        case(11, j, 0.5, 1.01)
        bef[mpt[1, j], 11] = -1.0e-15
        bef[wpt[j], 11] = -1.0e-20
    case(3, 7, 0.9, 2.0)
    case(3, 0, 0.1, 0.3)
    for j in (4, 5, 6):
        case(9, j, 0.95, 1.05)
    def tiny_level(k, mass):
        """every section of level k, every row (number included) scaled to a dry mass of mass g/mol"""
        for j in range(nb_):
            f = mass/grow[2, j, k]
            for r_ in list(mpt[:, j]) + [hpt[j], wpt[j], npt[j]]:
                bef[r_, k] *= f
            grow[0, j, k] *= f; grow[2, j, k] *= f

    # case 6: a whole level of empty sections
    tiny_level(5, 1.0e-31)
    grow[3, :, 5] = -1.0
    # case 20: dry mass 1.2e-30 (above smallmassbb), dry volume below 1e-30 (smallvolbb)
    tiny_level(19, 1.2e-30)
    # case 21: dry mass 1e-25 (below smallmassaa, above smallmassbb), sections 2-4 relocating
    tiny_level(20, 1.0e-25)
    for j in mid:
        case(20, j, 0.9, 1.3)
    for j in mid:
        case(16, j, 0.985, 1.01)
        case(17, j, 1.0/3.0 + 5.0e-5, 1.3)
        case(18, j, 2.0/3.0 - 5.0e-5, 1.3)
    for j in mid:
        case(12, j, 0.995, 1.1)
        case(13, j, 0.005, 0.9)
    eps = np.finfo(float).eps
    for j, m in zip(mid, (1, 2, 3)):
        case(14, j, 0.5, 1.0 + m*eps)
        case(15, j, 0.5, 1.0 - m*eps/2)
    for k in range(21):
        rin[:bef.shape[0], k] = bef[:, k]
    v['ms_rsub_bef'] = bef
    v['rsub_in'] = rin
    v['ms_grow'] = grow
    v.pop('coag_fink', None)
    esm_dump.to_flat(d, out + '.flat')
    doc = json.load(open(src))
    for name, arr in (('ms_rsub_bef', bef), ('rsub_in', rin), ('ms_grow', grow)):
        doc['vars'][name]['data'] = [float(x) for x in arr.reshape(-1, order='F')]
        doc['vars'][name]['kind'] = 'real64'
    with open(out + '.json', 'w') as f:
        json.dump(doc, f)


if __name__ == '__main__':
    main()
