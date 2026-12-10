import json, sys
src, dst, theta = sys.argv[1], sys.argv[2], sys.argv[3] == '1'
d = json.load(open(src))
ops = d['operators']
ops['astem']['select']['components'] = [c for c in ops['astem']['select']['components'] if c != 'SecMove']
new = {}
for k, v in ops.items():
    new[k] = v
    if k == 'astem':
        new['secmove'] = {"select": {"components": ["SecMoveStep", "Host"]}, "bind_dt": {"Aerosol.dt_grown": "node"}}
d['operators'] = new
seq = d['schedule']['sequence']
i = next(n for n, x in enumerate(seq) if x.get('id') == 'astem_substeps')
seq.insert(i + 1, {"id": "section_moving", "leaf": "secmove", "alg": "BackwardEuler", "dt": "step", "linsolve": "dense_lu",
                   "jacobian": "symbolic", "uses_increment": [{"from": "astem_substeps", "states": {"Aerosol.r_grown": "Aerosol.r"}}]})
if theta:
    pm = next(x for x in seq if x.get('leaf') == 'particle_mix')
    pm['alg'] = 'Theta'; pm['theta'] = 0.75
d['description'] = d['description'].replace(" Section moving stays inside the ASTEM leaf.", "") + (
    " 2026-12-07: particle emissions coupled (EqWeFiC aerosol-particle-emissions); section moving is its own leaf after the ASTEM subcycle, "
    "driven by the subcycle's increment of Aerosol.r (EqWeFiC section-moving-step, uses_increment)" + (
    "; particle mixing with theta 0.75, as WRF's vertmx (alfa_explicit 0.25, beta_implicit 0.75)." if theta else "."))
json.dump(d, open(dst, 'w'), indent=1)
print(dst)
