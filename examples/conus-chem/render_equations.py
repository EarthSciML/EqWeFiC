"""The equations of a coupled document as they are written, component by component, in Markdown.

  render_equations.py <coupled.esm> <out.md> [--esm esm] [--only NAME ...]

`esm pretty` on a coupled document shows what the tools make of it: columns repeated over the grid, derivatives already replaced
by a scheme. This renders each mounted file by itself, once, and says how the document uses it: over which axes it is applied,
which component it is composed with, and which files define its derivatives. Set ESD_ROOT as for a run.
"""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess


def side(species):
    """One side of a reaction."""
    terms = []
    for s in species or []:
        n = s.get("stoichiometry", 1)
        factor = "" if n == 1 else f"{n:g}\\," if isinstance(n, (int, float)) else "(\\ldots)\\,"
        terms.append(factor + "\\mathrm{" + s["species"].replace("_", "\\_") + "}")
    return " + ".join(terms) or "\\varnothing"


def reaction_systems(path):
    """A file's reaction systems, one mounted from another file included."""
    systems = json.loads(path.read_text()).get("reaction_systems", {})
    for name, s in systems.items():
        if "ref" in s:
            found = reaction_systems(path.parent / s["ref"])
            systems[name] = found.get(s.get("reaction_system", name)) or next(iter(found.values()))
    return systems


def render(esm, path):
    """{model or reaction system: [formulas]} of one file, from `esm pretty`'s own output."""
    run = subprocess.run([esm, "pretty", "-f", "markdown", path], capture_output=True, text=True)
    if run.returncode:
        return None, run.stderr.strip().splitlines()[-1:]
    systems = reaction_systems(Path(path))
    found, name = {}, None
    for line in run.stdout.splitlines():
        head = re.match(r"(?:Model|Reaction System): (\S+)", line)
        if head:
            name = head[1]
        formula = re.match(r"\s+Eq \d+: (.*)", line)
        rate = re.match(r"\s+Reaction (\d+): rate = (.*)", line)
        if name and formula:
            found.setdefault(name, []).append(formula[1])
        elif name and rate:  # `esm pretty` prints the rate only; what reacts is in the file, in the same order
            r = systems[name]["reactions"][int(rate[1]) - 1]
            found.setdefault(name, []).append(f"{side(r['substrates'])} \\xrightarrow{{{rate[2]}}} {side(r['products'])}")
    return found, None


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("document", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--esm", default="esm")
    p.add_argument("--only", nargs="*", help="only these components")
    a = p.parse_args()
    d = json.loads(a.document.read_text())
    here = a.document.parent
    mounts = {**d.get("models", {}), **d.get("reaction_systems", {})}
    composed, schemes = {}, {}
    for c in d.get("coupling", []):
        if c["type"] == "operator_compose":
            target, operator = c["systems"]
            composed.setdefault(operator, []).append(target)
            for k, refs in c.get("operator_imports", {}).items():
                schemes.setdefault(k, []).extend(r["ref"] for r in refs)
    files, inline, failed = {}, [], []
    for name, m in mounts.items():
        if a.only and name not in a.only:
            continue
        if "ref" in m:
            files.setdefault(os.path.normpath(here / m["ref"]), []).append(name)
        else:
            inline.append(name)
    lines = [f"# {a.document.name}", ""]
    for path, names in files.items():
        found, error = render(a.esm, path)
        if error is not None:
            failed.append(path)
            print(f"not rendered: {path}: {' '.join(error)[:200]}")
            continue
        lines += [f"## {', '.join(names)}", "", f"`{os.path.relpath(path, here)}`", ""]
        for name in names:
            m, notes = mounts[name], []
            if m.get("lift_over"):
                notes.append(f"applied at every ({', '.join(m['lift_over'])})")
            if name in composed:
                notes.append("acts on every state of " + " and ".join(composed[name]))
            refs = schemes.get(name, []) + [r["ref"] for r in m.get("operator_imports", [])]
            if refs:
                notes.append("schemes: " + ", ".join(f"`{Path(r).stem}`" for r in refs))
            if notes:
                lines += [f"- {name}: {'; '.join(notes)}"]
        lines += [""] + [x for formulas in found.values() for f in formulas for x in ("$$", f, "$$", "")]
    if inline:
        lines += ["## Written in the document itself", "", ", ".join(inline), ""]
    a.out.write_text("\n".join(lines) + "\n")
    print(f"{len(files) - len(failed)} of {len(files)} files, {sum(x == '$$' for x in lines) // 2} formulas")
    return len(failed) > 0


if __name__ == "__main__":
    raise SystemExit(main())
