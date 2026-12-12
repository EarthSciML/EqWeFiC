#!/usr/bin/env python3
"""Make a single-column case directory for EarthSciIntegrator (copy of make_scm_case.py, 2026-12-01,
extended for the EqAtmChem-SCM chemistry column).

usage: make_chem_case.py <eqwefic checkout> <case dir> [--doc couplings/eqatmchem_scm.esm]
                         [--test <test id>] [--run-config <run.json>]... [--kelvin]

Differences from make_scm_case.py:
- a mount that names its model (`{"ref": ..., "model": "Column"}`) gets its defaults written into that
  model of the referenced file;
- --kelvin mounts the Kelvin unknown of couplings/mosaic_kelvin_equilibrium.esm (model Kelvin, bound to
  NLEV and NBIN) and wires it as that document does, with the gas-particle column's given water activity
  as the solved one: Kelvin.aw -> GasParticle.ah2o_a (which feeds Ps.ah2o_a and Zsr.a_w through
  lib/mosaic_gas_particle_processes.esm), Ps.aw0 -> Kelvin.aw0, Ps.kelvin_residual -> Kelvin.residual.
  The test's GasParticle.ah2o_a (the Fortran's last Kelvin iterate) is kept in case_test.json, not
  written as a default.

Copies components/, couplings/ and lib/ of the EqWeFiC checkout into <case dir>, then
rewrites the chosen coupled document so that the chosen inline test's
parameter_overrides and initial_conditions become the document's defaults (the
integrator plans a document, not a test), drops the `ic` equations of the states
whose initial value becomes a default (an `ic` equation takes precedence over a
default), and drops the document's tests. Each
--run-config is copied next to the document (couplings/). Nothing is generated: the
equations are the checkout's, byte for byte, except those defaults.
"""
import argparse
import json
import shutil
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("src")
ap.add_argument("case")
ap.add_argument("--doc", default="couplings/eqatmchem_scm.esm")
ap.add_argument("--kelvin", action="store_true")
ap.add_argument("--kelvin-target", default="GasParticle.ah2o_a", help="the given water activity the Kelvin root replaces (Column.ah2o_a in couplings/mosaic_column.esm)")
ap.add_argument("--test", default=None)
ap.add_argument("--run-config", action="append", default=[])
ap.add_argument("--out-name", default=None, help="file name of the case document (default: the doc's)")
ap.add_argument("--state", default=None, help="a couplings/tests/eqweather_scm_step<N>_state.json sidecar (EqWeFiC tools/extract_scm_step_state.py): its initial_conditions and parameter_overrides replace the test's")
a = ap.parse_args()

src, case = Path(a.src), Path(a.case)
case.mkdir(parents=True, exist_ok=True)
for d in ["components", "couplings", "lib"]:
    if (case / d).exists():
        shutil.rmtree(case / d)
    shutil.copytree(src / d, case / d)

doc = json.loads((src / a.doc).read_text())
top = doc["models"]
# The test-carrying model: the one with tests.
owner = [k for k, m in top.items() if m.get("tests")]
assert len(owner) == 1, owner
owner = owner[0]
m = top[owner]
tests = m["tests"]
t = tests[0] if a.test is None else next(x for x in tests if x["id"] == a.test)


def drop_ic(model, name):
    """Drops the model's `ic(name) = ...` equations and returns how many there were.

    An `ic` equation takes precedence over the variable's `default` (esm-spec), so a
    state whose initial value this script writes as its default must not keep one:
    EqWeFiC's documents carry `ic(x) = 0.0` placeholders that their tests override
    with `initial_conditions`, and the integrator plans the document, not the test.
    """
    eqs = model.get("equations", [])
    keep = [e for e in eqs if not (isinstance(e.get("lhs"), dict) and e["lhs"].get("op") == "ic"
                                   and e["lhs"].get("args") == [name])]
    model["equations"] = keep
    return len(eqs) - len(keep)


def set_default(path, value, initial=False):
    if path.startswith(owner + "."):
        path = path[len(owner) + 1:]
    if "." in path:
        sub, name = path.split(".", 1)
        if sub in top and "ref" in top[sub]:
            # A mounted component: the case's copy of its file gets the default
            # (the case directory is private to this case).
            f = (case / Path(a.doc).parent / top[sub]["ref"]).resolve()
            leaf = json.loads(f.read_text())
            if "model" in top[sub]:
                lm = leaf["models"][top[sub]["model"]]
            else:
                (lm,) = [x for x in leaf["models"].values()] if len(leaf["models"]) == 1 else [None]
            assert lm is not None, f"{f}: one model expected"
            lm["variables"][name]["default"] = value
            if initial:
                dropped.append((path, drop_ic(lm, name)))
            f.write_text(json.dumps(leaf, indent=1))
            return
    var = m["variables"][path]
    var["default"] = value
    if initial:
        dropped.append((path, drop_ic(m, path)))


dropped = []


po = dict(t.get("parameter_overrides", {}))
ic = dict(t.get("initial_conditions", {}))
if a.state:
    st = json.loads(Path(a.state).read_text())
    po.update(st["parameter_overrides"])
    ic.update(st["initial_conditions"])
kelvin_given = None
if a.kelvin:
    kelvin_given = po.pop(a.kelvin_target)
    top["Kelvin"] = {"ref": "./mosaic_kelvin_equilibrium.esm", "model": "Kelvin",
                     "bindings": {"NLEV": "NLEV", "NBIN": "NBIN"}}
    doc["coupling"] += [
        {"type": "variable_map", "from": "Kelvin.aw", "to": a.kelvin_target, "transform": "param_to_var",
         "description": "the bin water activity: the Kelvin equilibrium's root (mosaic_kelvin_equilibrium.esm)"},
        {"type": "variable_map", "from": "Ps.aw0", "to": "Kelvin.aw0", "transform": "param_to_var",
         "description": "the ambient water activity, the starting value"},
        {"type": "variable_map", "from": "Ps.kelvin_residual", "to": "Kelvin.residual", "transform": "param_to_var",
         "description": "the Kelvin residual, constrained to zero"},
    ]
for k, v in po.items():
    set_default(k, v)
for k, v in ic.items():
    set_default(k, v, initial=True)
for k in top:
    top[k].pop("tests", None)
info = {"test": t["id"], "time_span": t.get("time_span"), "assertions": t.get("assertions", []),
        "initial_conditions": ic, "kelvin_given_ah2o_a": kelvin_given}
out = case / Path(a.doc).parent / (a.out_name or Path(a.doc).name)
out.write_text(json.dumps(doc, indent=1))
(case / "case_test.json").write_text(json.dumps(info, indent=1))
for rc in a.run_config:
    shutil.copy(rc, case / Path(a.doc).parent / Path(rc).name)
print(f"wrote {out} from test {t['id']}")
n = sum(c for _, c in dropped)
print(f"dropped {n} ic equations of states whose initial value is now their default"
      + (f"; kept: {[e['lhs']['args'][0] for e in m.get('equations', []) if isinstance(e.get('lhs'), dict) and e['lhs'].get('op') == 'ic']}"))
