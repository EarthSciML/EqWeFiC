"""Edit a JSON file's text in place, element by element, leaving every other byte as it was (for hand-laid-out
.esm files that no JSON writer reproduces)."""
import json
import re

_WS = re.compile(r"\s*")
_dec = json.JSONDecoder()


def _ws(t, i):
    return _WS.match(t, i).end()


def _skip(t, i):
    """end of the JSON value starting at i (i at its first character)"""
    _, end = _dec.raw_decode(t, i)
    return end


def _children(t, i):
    """(key or index, value start, value end) of the object or array starting at t[i]"""
    out = []
    obj = t[i] == "{"
    j = _ws(t, i + 1)
    if t[j] in "}]":
        return out
    n = 0
    while True:
        if obj:
            key, j = _dec.raw_decode(t, j)
            j = _ws(t, j)
            assert t[j] == ":"
            j = _ws(t, j + 1)
        else:
            key = n
        e = _skip(t, j)
        out.append((key, j, e))
        n += 1
        j = _ws(t, e)
        if t[j] == ",":
            j = _ws(t, j + 1)
            continue
        assert t[j] in "}]"
        return out


def _find(t, path):
    i = _ws(t, 0)
    for p in path:
        for k, s, e in _children(t, i):
            if k == p:
                i = s
                break
        else:
            raise KeyError(path)
    return i


def _line_indent(t, i):
    ls = t.rfind("\n", 0, i) + 1
    return t[ls:_ws(t, ls)] if t[ls:i].strip() == "" or True else ""


def _ser(v, ind, step):
    s = json.dumps(v, indent=step)
    return s.replace("\n", "\n" + ind)


def _start_of_member(t, vs):
    """start of the member line containing the value starting at vs (the key for an object member)"""
    ls = t.rfind("\n", 0, vs) + 1
    return ls


def set_member(t, path, key, value, after=None, step=2):
    """object at `path`: replace `key`'s value, or insert key after member `after` (or at the end)"""
    o = _find(t, path)
    ch = _children(t, o)
    for k, s, e in ch:
        if k == key:
            ind = t[_start_of_member(t, s):_ws(t, _start_of_member(t, s))]
            return t[:s] + _ser(value, ind, step) + t[e:]
    tgt = next((c for c in ch if c[0] == after), ch[-1])
    ms = _start_of_member(t, tgt[1])
    ind = t[ms:_ws(t, ms)]
    ins = ",\n" + ind + json.dumps(key) + ": " + _ser(value, ind, step)
    return t[:tgt[2]] + ins + t[tgt[2]:]


def set_item(t, path, match, value, after_match=None, step=2):
    """array at `path`: replace the item for which match(item) holds, or insert after the item after_match picks"""
    a = _find(t, path)
    ch = _children(t, a)
    items = [(json.loads(t[s:e]), s, e) for _, s, e in ch]
    for v, s, e in items:
        if match(v):
            ind = t[t.rfind("\n", 0, s) + 1:s]
            return t[:s] + _ser(value, ind, step) + t[e:]
    tgt = next((x for x in items if after_match and after_match(x[0])), items[-1])
    s, e = tgt[1], tgt[2]
    ind = t[t.rfind("\n", 0, s) + 1:s]
    return t[:e] + ",\n" + ind + _ser(value, ind, step) + t[e:]
