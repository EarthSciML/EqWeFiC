"""Helpers shared by the EqWeFiC edit scripts."""
import json


def ix(*a):
    return {"op": "index", "args": list(a)}


def op(o, *a):
    return {"op": o, "args": list(a)}


def ife(c, a, b):
    return op("ifelse", c, a, b)


def faq(out, ranges, expr):
    return {"op": "faq", "output_idx": out, "args": [],
            "ranges": {k: {"from": v} for k, v in ranges.items()}, "expr": expr}


def load(p):
    s = p.read_text()
    ind = 1 if s.startswith("{\n \"") else 2
    return json.loads(s), (ind, s.endswith("\n"), s.isascii())


def save(p, d, fmt):
    ind, nl, ascii_only = fmt
    p.write_text(json.dumps(d, indent=ind, ensure_ascii=ascii_only) + ("\n" if nl else ""))


def set_vars(m, new, after):
    v = {k: x for k, x in m["variables"].items() if k not in new}
    out = {}
    for k, x in v.items():
        out[k] = x
        if k == after:
            out.update(new)
    if after not in v:
        out.update(new)
    m["variables"] = out


def lhs_key(e):
    l = e["lhs"]
    if isinstance(l, str):
        return l
    if isinstance(l, dict) and l.get("op") == "D":
        return "D:" + l["args"][0]
    return json.dumps(l, sort_keys=True)


def set_eqs(m, new, after):
    keys = {lhs_key(e) for e in new}
    eqs = [e for e in m["equations"] if lhs_key(e) not in keys]
    i = next((j for j, e in enumerate(eqs) if lhs_key(e) == after), len(eqs) - 1)
    m["equations"] = eqs[:i + 1] + list(new) + eqs[i + 1:]


def set_coupling(doc, new, after_pred):
    keys = {(c["from"], c["to"]) for c in new}
    cs = [c for c in doc["coupling"] if (c.get("from"), c.get("to")) not in keys]
    i = next((j for j, c in enumerate(cs) if after_pred(c)), len(cs) - 1)
    doc["coupling"] = cs[:i + 1] + list(new) + cs[i + 1:]


