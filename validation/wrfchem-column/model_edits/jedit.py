"""Text-preserving edits of large JSON (.esm) documents.

Every edit touches only the text of the value it changes; the rest of the file keeps its
formatting byte for byte. Paths are lists of dict keys / list indices.  New values are written
with json.dumps(indent=2) re-indented to where they land.
"""
import json
import re

_dec = json.JSONDecoder()
_ws = re.compile(r'[ \t\n\r]*')


def _skip(t, i):
    return _ws.match(t, i).end()


def _value_end(t, i):
    _, e = _dec.raw_decode(t, i)
    return e


def _dict_entries(t, i):
    """i at '{'. Yields (key, key_start, val_start, val_end)."""
    assert t[i] == '{', t[i:i + 20]
    i = _skip(t, i + 1)
    if t[i] == '}':
        return
    while True:
        ks = i
        key, i = _dec.raw_decode(t, i)
        i = _skip(t, i)
        assert t[i] == ':'
        vs = _skip(t, i + 1)
        ve = _value_end(t, vs)
        yield key, ks, vs, ve
        i = _skip(t, ve)
        if t[i] == ',':
            i = _skip(t, i + 1)
            continue
        assert t[i] == '}', t[i:i + 40]
        return


def _list_entries(t, i):
    assert t[i] == '[', t[i:i + 20]
    i = _skip(t, i + 1)
    if t[i] == ']':
        return
    while True:
        vs = i
        ve = _value_end(t, vs)
        yield vs, ve
        i = _skip(t, ve)
        if t[i] == ',':
            i = _skip(t, i + 1)
            continue
        assert t[i] == ']', t[i:i + 40]
        return


def span(t, path):
    i = _skip(t, 0)
    for p in path:
        if isinstance(p, str):
            for key, ks, vs, ve in _dict_entries(t, i):
                if key == p:
                    i = vs
                    break
            else:
                raise KeyError(p)
        else:
            for n, (vs, ve) in enumerate(_list_entries(t, i)):
                if n == p:
                    i = vs
                    break
            else:
                raise IndexError(p)
    return i, _value_end(t, i)


def get(t, path):
    s, e = span(t, path)
    return json.loads(t[s:e])


def _indent_of(t, pos):
    ls = t.rfind('\n', 0, pos) + 1
    return len(t[ls:pos]) - len(t[ls:pos].lstrip(' '))


def _fmt(v, ind):
    s = json.dumps(v, indent=2, ensure_ascii=False)
    return s.replace('\n', '\n' + ' ' * ind)


def replace(t, path, value):
    s, e = span(t, path)
    # indentation of the line holding the key/value start
    ind = _indent_of(t, s)
    return t[:s] + _fmt(value, ind) + t[e:]


def dict_set(t, path, key, value, after=None):
    """Set dict entry `key` (replace in place if present, else insert after `after` or at the end)."""
    s, e = span(t, path)
    ents = list(_dict_entries(t, s))
    for k, ks, vs, ve in ents:
        if k == key:
            return t[:vs] + _fmt(value, _indent_of(t, ks)) + t[ve:]
    if not ents:
        ind = _indent_of(t, s) + 2
        new = '{\n' + ' ' * ind + json.dumps(key) + ': ' + _fmt(value, ind) + '\n' + ' ' * (ind - 2) + '}'
        return t[:s] + new + t[e:]
    if after is None:
        k, ks, vs, ve = ents[-1]
    else:
        k, ks, vs, ve = next(x for x in ents if x[0] == after)
    ind = _indent_of(t, ks)
    sep = ',\n' + ' ' * ind if '\n' in t[s:ks] else ', '
    return t[:ve] + sep + json.dumps(key, ensure_ascii=False) + ': ' + _fmt(value, ind) + t[ve:]


def dict_del(t, path, key):
    s, e = span(t, path)
    ents = list(_dict_entries(t, s))
    for n, (k, ks, vs, ve) in enumerate(ents):
        if k == key:
            if n + 1 < len(ents):
                return t[:ks] + t[ents[n + 1][1]:]
            if n > 0:
                return t[:ents[n - 1][3]] + t[ve:]
            return t[:s] + '{}' + t[e:]
    return t


def list_insert(t, path, index, values):
    """Insert values before position `index` (len = append)."""
    if not values:
        return t
    s, e = span(t, path)
    ents = list(_list_entries(t, s))
    if not ents:
        ind = _indent_of(t, s) + 2
        body = (',\n' + ' ' * ind).join(_fmt(v, ind) for v in values)
        return t[:s] + '[\n' + ' ' * ind + body + '\n' + ' ' * (ind - 2) + ']' + t[e:]
    ind = _indent_of(t, ents[0][0])
    multiline = '\n' in t[s:ents[0][0]]
    sep = (',\n' + ' ' * ind) if multiline else ', '
    body = sep.join(_fmt(v, ind) for v in values)
    if index >= len(ents):
        return t[:ents[-1][1]] + sep + body + t[ents[-1][1]:]
    vs = ents[index][0]
    return t[:vs] + body + sep + t[vs:]


def list_del(t, path, index):
    s, e = span(t, path)
    ents = list(_list_entries(t, s))
    if len(ents) == 1:
        return t[:s] + '[]' + t[e:]
    if index + 1 < len(ents):
        return t[:ents[index][0]] + t[ents[index + 1][0]:]
    return t[:ents[index - 1][1]] + t[ents[index][1]:]
