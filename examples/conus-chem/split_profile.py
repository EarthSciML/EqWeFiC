"""Split a sample's time per column and step by document, from run_sample.py's --profile output.

  split_profile.py <out dir> [<out dir of another runner or plan> ...] [--least 0.5]

For each directory: every schedule node that takes at least --least ms itself, every document by where it is evaluated
(calls per column and step, what a call serves, ms), and every solve's counts. The columns are profile_all.json less
profile_first.json, so what the runner sets up on first use is left out. Times are scaled by the ratio of the
unprofiled time in costs.json (each column's faster round, as in sample_table.py) to the profiled time, which is printed. "whole" is a call over the
whole column. With several directories a last table puts their documents side by side; compare times only between
directories run in one job.
"""
import argparse
import json
from pathlib import Path
from statistics import mean


def total(rows, key, fields):
    out = {}
    for r in rows:
        x = out.setdefault(tuple(r[k] for k in key), dict.fromkeys(fields, 0))
        for f in fields:
            x[f] += r.get(f, 0)
    return out


def per_column(d):
    """(ms per column unprofiled, scale, {part: {key: {field: value per column}}})."""
    every, first = (json.loads((d / f"profile_{n}.json").read_text()) for n in ("all", "first"))
    costs = json.loads((d / "costs.json").read_text())
    n = len(costs["columns"])
    ms = 1e3 * mean(min(c["seconds"] for c in one) for one in zip(*costs["rounds"]))
    profiled = 1e3 * (every["run"]["seconds"] - first["run"]["seconds"]) / n
    parts = {}
    for part, key, fields in (("nodes", ("path",), ("invocations", "seconds", "self_seconds")),
                              ("documents", ("document", "at"), ("evaluations", "served", "seconds")),
                              ("solves", ("path",), [k for k, v in (every["solves"] or [{}])[0].items() if type(v) is int])):
        a, b = total(every[part], key, fields), total(first[part], key, fields)
        parts[part] = {k: {f: (v - b.get(k, {}).get(f, 0)) / n * (1e3 * ms / profiled if "seconds" in f else 1)
                           for f, v in x.items()} for k, x in a.items()}
    return costs["processor"], n, ms, ms / profiled, parts


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("dirs", nargs="+", type=Path)
    p.add_argument("--least", type=float, default=0.5, help="leave out rows below this many ms")
    a = p.parse_args()
    side = []
    for d in a.dirs:
        processor, n, ms, scale, parts = per_column(d)
        print(f"\n## {d}\n\n{processor}, {n} columns: {ms:.1f} ms per column and step; profiled times scaled by {scale:.3f}\n")
        print("| Node | Invocations | ms, itself |\n| --- | ---: | ---: |")
        for (path,), x in parts["nodes"].items():
            if x["self_seconds"] >= a.least:
                print(f"| `{path}` | {x['invocations']:.1f} | {x['self_seconds']:.1f} |")
        print("\n| Document | Evaluated at | Calls | Served by a call | ms |\n| --- | --- | ---: | ---: | ---: |")
        documents, rest = parts["documents"], 0.0
        for (name, at), x in sorted(documents.items(), key=lambda t: -t[1]["seconds"]):
            if x["seconds"] < a.least:
                rest += x["seconds"]
                continue
            served = f"{x['served'] / x['evaluations']:.2f}" if x["served"] > 0 and x["evaluations"] > 0 else "whole"
            print(f"| `{name}` | {at} | {x['evaluations']:.1f} | {served} | {x['seconds']:.1f} |")
        inside = sum(x["seconds"] for x in documents.values())
        print(f"| smaller documents | | | | {rest:.1f} |\n| outside documents | | | | {ms - inside:.1f} |")
        if parts["solves"]:
            fields = [f for f in next(iter(parts["solves"].values()))]
            print("\n| Solve | " + " | ".join(f.replace("_", " ") for f in fields) + " |\n| --- |" + " ---: |" * len(fields))
            for (path,), x in parts["solves"].items():
                print(f"| `{path}` | " + " | ".join(f"{x[f]:.1f}" for f in fields) + " |")
        names = {}
        for (name, _), x in documents.items():
            names[name] = names.get(name, 0.0) + x["seconds"]
        side.append({"whole": ms, "outside documents": ms - inside, **names})
    if len(side) > 1:
        print("\n## Side by side, ms per column and step\n\n| | " + " | ".join(d.name for d in a.dirs) + " |\n| --- |" + " ---: |" * len(side))
        for name in sorted(set().union(*side), key=lambda k: -max(s.get(k, 0.0) for s in side)):
            if max(s.get(name, 0.0) for s in side) >= a.least:
                print(f"| `{name}` | " + " | ".join(f"{s[name]:.1f}" if name in s else "" for s in side) + " |")


if __name__ == "__main__":
    main()
