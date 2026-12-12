"""Experiment variants of a tolerance-mode config: python3 tolerance_variants.py <src> <dst> key=val ...
alg=BE|ROS2  freeze=1|0  hmax=<s> (fixed-limit substeps, no tolerance) | reltol=<r>  mesa=initial|previous  mesares=<r>"""
import json, sys
src, dst = sys.argv[1:3]
kv = dict(a.split("=", 1) for a in sys.argv[3:])
d = json.load(open(src))
sub = next(n for n in d["schedule"]["sequence"] if n.get("id") == "astem_substeps")
seq = sub["subcycle"]["sequence"]
leaf = next(n for n in seq if n.get("leaf") == "astem")
if kv.get("alg", "BE") != "BE":
    for k in ("implicit_solve",):
        leaf.pop(k, None)
    leaf["alg"] = kv["alg"]
if kv.get("freeze", "1") == "0":
    leaf.pop("freeze", None)
mesa = next(n for n in seq if n.get("solve") == "mesa")
if "mesa" in kv:
    mesa["warm_start"] = kv["mesa"]
if "mesares" in kv:
    mesa["method"]["converged"]["residual"] = float(kv["mesares"])
if "mesaiter" in kv:
    mesa["method"]["maxiter"] = int(kv["mesaiter"])
if "hmax" in kv:
    sub.pop("tolerance", None)
    sub["limits"] = [{"max": float(kv["hmax"])}]
if "reltol" in kv:
    sub["tolerance"]["reltol"] = float(kv["reltol"])
json.dump(d, open(dst, "w"), indent=1)
