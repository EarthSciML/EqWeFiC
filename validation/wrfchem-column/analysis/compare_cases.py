#!/usr/bin/env python3
"""Compare two case directories document by document, as JSON (key order and formatting ignored).

usage: compare_cases.py <case A> <case B> [--files <glob> ...] [--skip <glob> ...] [--ignore-descriptions]
                        [--ignore-keys KEY ...] [--max N]

For every *.esm and *.json under components/, couplings/ and lib/ (or the --files globs, relative to the case),
prints whether the two parse to the same value; where they do not, the first N differing paths
(models/<model>/variables/<name>/..., coupling[<i>], schedule/...). Coupling lists are compared as sets of entries,
since an edit script may append an entry another put elsewhere. --ignore-descriptions drops every "description"
key first (run configs accumulate a note per edit); --ignore-keys drops the named keys everywhere (e.g. tests, which
a case never runs, and metadata). A file in one case only is listed.
"""
import argparse
import fnmatch
import json
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("a")
ap.add_argument("b")
ap.add_argument("--files", nargs="*", default=None)
ap.add_argument("--skip", nargs="*", default=[])
ap.add_argument("--ignore-descriptions", action="store_true")
ap.add_argument("--ignore-keys", nargs="*", default=[])
ap.add_argument("--max", type=int, default=12)
args = ap.parse_args()
A, B = Path(args.a), Path(args.b)


def files(root):
    if args.files:
        out = set()
        for g in args.files:
            out |= {str(p.relative_to(root)) for p in root.glob(g) if p.is_file()}
    else:
        out = {str(p.relative_to(root)) for d in ("components", "couplings", "lib") if (root / d).exists()
               for p in (root / d).rglob("*") if p.suffix in (".esm", ".json") and p.is_file()}
    return {f for f in out if not any(fnmatch.fnmatch(f, s) for s in args.skip)}


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items()
                if not (args.ignore_descriptions and k == "description") and k not in args.ignore_keys}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def diff(a, b, p, out):
    if len(out) > args.max:
        return
    if type(a) is not type(b) and not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
        out.append(f"{p}: {str(a)[:120]} | {str(b)[:120]}")
    elif isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a:
                out.append(f"{p}/{k}: only in B")
            elif k not in b:
                out.append(f"{p}/{k}: only in A")
            else:
                diff(a[k], b[k], f"{p}/{k}", out)
    elif isinstance(a, list):
        if p.endswith("/coupling") or len(a) != len(b):
            ka = [json.dumps(x, sort_keys=True) for x in a]
            kb = [json.dumps(x, sort_keys=True) for x in b]
            for x in ka:
                if x not in kb:
                    out.append(f"{p}: entry only in A: {x[:200]}")
            for x in kb:
                if x not in ka:
                    out.append(f"{p}: entry only in B: {x[:200]}")
            if not out and len(a) != len(b):
                out.append(f"{p}: same entries, {len(a)} and {len(b)} of them")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                diff(x, y, f"{p}[{i}]", out)
    elif a != b:
        out.append(f"{p}: {str(a)[:120]} | {str(b)[:120]}")


fa, fb = files(A), files(B)
same = 0
for f in sorted(fa - fb):
    print(f"only in A: {f}")
for f in sorted(fb - fa):
    print(f"only in B: {f}")
for f in sorted(fa & fb):
    if (A / f).read_bytes() == (B / f).read_bytes():
        same += 1
        continue
    da, db = strip(json.loads((A / f).read_text())), strip(json.loads((B / f).read_text()))
    out = []
    diff(da, db, "", out)
    if not out:
        same += 1
        continue
    print(f"DIFFERS {f}")
    for line in out[:args.max]:
        print("   ", line)
print(f"{same} of {len(fa & fb)} common files equal as JSON")
