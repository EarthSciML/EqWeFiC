"""Schedule MOSAIC's non-volatile stage (and, with --part pergas, ASTEM's per-gas non-negative
liquid update) in a run configuration. EqWeFiC branches astem-non-volatiles / astem-per-gas-update.

usage: python3 add_nonvol_runcfg.py [--part nonvol|pergas|all] [--mode auto|wrf|tol] <run.json> [...]

Edits each run configuration in place; idempotent. Needs the model edits of edit_model.py (same
--part) in the case, and #65's add_form_elec_map.py already applied (it binds Rates.dt_sub on the
astem leaf). Mode "auto" calls the configuration tolerance mode when its subcycle astem_substeps
has a "tolerance" entry, WRF-rule mode otherwise.

--part nonvol
  WRF-rule mode: operator "nonvol" (select components NonVol plus the astem operator's components
  other than Rates, i.e. Host, which the gas terms read) and the leaf
     {"id": "nonvol", "leaf": "nonvol", "alg": "ForwardEuler", "dt": "step",
      "bind_dt": {"NonVol.dt_nv": "node"}}
  in astem_substeps right after tiny_seed: ForwardEuler over the node interval with dt_nv bound to
  it is exactly ASTEM_non_volatiles' exponential update over that interval.
  Tolerance mode: NonVol is added to the "astem" operator's components (dt_nv stays 0: the plain
  kg*gas rate, integrated by the error-controlled step with the rest of ASTEM).
--part pergas (WRF-rule mode only; tolerance configurations are left alone)
  The astem leaf becomes {"alg": "ForwardEuler", "dt": "step"} with bind_dt
  {"Rates.dt_sub": "node", "Rates.dt_semi": "node"}; implicit_solve, linsolve, jacobian and
  freeze are dropped. ForwardEuler of Rates.daer at dt_semi = h is WRF's per-gas update
  (ASTEM_semi_volatiles' non-negative gas and implicit liquid) over the sub-step.
"""
import argparse
import json

ap = argparse.ArgumentParser()
ap.add_argument("--part", default="nonvol", choices=["nonvol", "pergas", "all"])
ap.add_argument("--mode", default="auto", choices=["auto", "wrf", "tol"])
ap.add_argument("files", nargs="+")
args = ap.parse_args()

NV_LEAF = {"id": "nonvol", "leaf": "nonvol", "alg": "ForwardEuler", "dt": "step", "bind_dt": {"NonVol.dt_nv": "node"}}


def find(n, pred):
    if isinstance(n, dict):
        if pred(n):
            return n
        for v in n.values():
            r = find(v, pred)
            if r is not None:
                return r
    elif isinstance(n, list):
        for v in n:
            r = find(v, pred)
            if r is not None:
                return r
    return None


for path in args.files:
    d = json.load(open(path))
    ops = d["operators"]
    sub = find(d["schedule"], lambda n: n.get("id") == "astem_substeps")
    if sub is None:
        raise SystemExit(f"{path}: no node astem_substeps")
    mode = args.mode if args.mode != "auto" else ("tol" if "tolerance" in sub else "wrf")
    seq = sub["subcycle"]["sequence"]
    ia = [i for i, n in enumerate(seq) if n.get("leaf") == "astem"]
    if len(ia) != 1:
        raise SystemExit(f"{path}: expected one astem leaf in astem_substeps, found {len(ia)}")
    astem = seq[ia[0]]
    comps = ops["astem"]["select"]["components"]
    if isinstance(comps, str):
        comps = ops["astem"]["select"]["components"] = [comps]
    if args.part in ("nonvol", "all"):
        if mode == "wrf":
            # the astem operator's other components (Host: the gas unit conversion its gas terms read)
            ops["nonvol"] = {"select": {"components": ["NonVol"] + [c for c in comps if c not in ("Rates", "NonVol")]}}
            if "NonVol" in comps:
                comps.remove("NonVol")
            seq[:] = [n for n in seq if n.get("id") != "nonvol"]
            it = [i for i, n in enumerate(seq) if n.get("id") == "tiny_seed"]
            if len(it) != 1:
                raise SystemExit(f"{path}: expected one tiny_seed node in astem_substeps")
            seq.insert(it[0] + 1, json.loads(json.dumps(NV_LEAF)))
        else:
            ops.pop("nonvol", None)
            seq[:] = [n for n in seq if n.get("id") != "nonvol"]
            if "NonVol" not in comps:
                comps.append("NonVol")
    if args.part in ("pergas", "all") and mode == "wrf":
        for k in ("implicit_solve", "linsolve", "jacobian", "freeze"):
            astem.pop(k, None)
        astem["alg"] = "ForwardEuler"
        astem["dt"] = "step"
        astem.setdefault("bind_dt", {}).update({"Rates.dt_sub": "node", "Rates.dt_semi": "node"})
    with open(path, "w") as f:
        json.dump(d, f, indent=1, ensure_ascii=False)
    print("ok", mode, path)
