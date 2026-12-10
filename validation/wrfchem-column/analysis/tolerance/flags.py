"""The ASTEM leaf's regime observeds: those whose value is one of a finite set of codes and is decided from a
continuous quantity (a comparison of a continuous value), read from the planned right-hand-side document.
usage: flags.py <derived/astem.rhs.esm> [--all]"""
import json, sys
d = json.load(open(sys.argv[1]))
CMP = {'<', '<=', '>', '>=', '==', '!='}
DISCRETE_TEMPLATES = {'mesa_path'}   # MOSAIC's phase path code (aerosol_phase_state), an integer 1..6
eqs = {}
states = set()
for mn, m in d['models'].items():
    for eq in m.get('equations', []):
        if isinstance(eq['lhs'], str):
            eqs[eq['lhs']] = eq['rhs']
        elif eq['lhs'].get('op') == 'D':
            states.add(eq['lhs']['args'][0])
def varying(v):
    return v in states or v in eqs
def names(e, out):
    if isinstance(e, str):
        out.add(e)
    elif isinstance(e, dict):
        for k, v in e.items():
            if k not in ('op', 'output_idx', 'ranges', 'name', 'wrt'):
                names(v, out)
    elif isinstance(e, list):
        for v in e:
            names(v, out)
    return out
finite = set()
def fin(e, idx=()):
    if isinstance(e, (int, float)):
        return True
    if isinstance(e, str):
        return e in finite or e in idx or not varying(e)
    if isinstance(e, dict):
        op = e.get('op')
        if op == 'const':
            return True
        if op in CMP | {'and', 'or', 'not'}:
            return True
        if op == 'ifelse':
            return fin(e['args'][1], idx) and fin(e['args'][2], idx)
        if op in ('+', '-', '*'):
            return all(fin(a, idx) for a in e['args'])
        if op == 'faq':
            return fin(e['expr'], tuple(e.get('output_idx', ())) + tuple(idx))
        if op == 'makearray':
            return all(fin(v, idx) for v in e.get('values', []))
        if op == 'index':
            return fin(e['args'][0], idx)
        if op == 'apply_operator':
            return e['name'] in DISCRETE_TEMPLATES
    return False
changed = True
while changed:
    changed = False
    for k, r in eqs.items():
        if k not in finite and isinstance(r, dict) and r.get('op') != 'const' and fin(r):
            finite.add(k); changed = True
def decides(e, idx=()):
    """a comparison (or discrete template) reading a continuous (non-finite) value"""
    if isinstance(e, dict):
        op = e.get('op')
        if op == 'faq':
            return decides(e['expr'], tuple(e.get('output_idx', ())) + tuple(idx))
        if op in CMP:
            vs = names(e['args'], set())
            return any(varying(v) and v not in finite for v in vs)
        if op == 'apply_operator' and e['name'] in DISCRETE_TEMPLATES:
            return True
        return any(decides(v, idx) for k, v in e.items() if k not in ('op',))
    if isinstance(e, list):
        return any(decides(v, idx) for v in e)
    return False
sel = sorted(k for k in finite if '--all' in sys.argv or decides(eqs[k]))
print('\n'.join(sel))
