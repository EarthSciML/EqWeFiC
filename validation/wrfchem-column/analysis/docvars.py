#!/usr/bin/env python3
"""usage: docvars.py <derived doc> [name ...]: states (D lhs), observeds, params; and which observeds reference each name."""
import json, sys
d = json.load(open(sys.argv[1]))
eqs, states, params = {}, set(), set()
def names(e, out):
    if isinstance(e, str): out.add(e)
    elif isinstance(e, dict):
        for k, v in e.items():
            if k not in ('op', 'output_idx', 'ranges', 'name', 'wrt', 'reduce'): names(v, out)
    elif isinstance(e, list):
        for v in e: names(v, out)
    return out
for mn, m in d['models'].items():
    for vn, v in m['variables'].items():
        if v.get('type') == 'parameter': params.add(vn)
    for eq in m.get('equations', []):
        if isinstance(eq['lhs'], str): eqs[eq['lhs']] = eq['rhs']
        elif eq['lhs'].get('op') == 'D': states.add(eq['lhs']['args'][0]); eqs['D(' + eq['lhs']['args'][0] + ')'] = eq['rhs']
print('models', list(d['models']), 'states', len(states), 'observeds', len(eqs), 'params', len(params))
for q in sys.argv[2:]:
    users = [k for k, r in eqs.items() if q in names(r, set())]
    print(q, 'state' if q in states else ('param' if q in params else ('observed' if q in eqs else '?')), 'used by', users[:30])
