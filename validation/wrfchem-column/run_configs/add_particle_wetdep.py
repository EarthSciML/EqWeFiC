#!/usr/bin/env python3
"""Large-scale rain scavenging of the particles as the step's last operator (run-config edit, both modes, idempotent).

usage: add_particle_wetdep.py <in run.json> <out run.json>

chem_driver calls wetdep_ls after the gas chemistry and MOSAIC, on sulf and on every aerosol species. The removal is an
in-place increment over the step, exposed by the model as increment/dt (ParticleWetDep.dc_dt), so one forward Euler
step of the chemistry step's length applies it exactly. The vapour's removal stays in the operator that owns it, the
gases' mixing, which runs before MOSAIC.
"""
import json
import sys

src, dst = sys.argv[1:]
d = json.load(open(src))
d["operators"]["particle_wetdep"] = {"select": {"components": ["ParticleWetDep", "Host"]}}
steps = d["schedule"]["sequence"]
if not any(n.get("leaf") == "particle_wetdep" for n in steps):
    steps.append({"id": "particle_wetdep", "leaf": "particle_wetdep", "alg": "ForwardEuler", "dt": "step"})
    d["description"] = d.get("description", "") + (
        " add_particle_wetdep.py: rain scavenging of the particles (wetdep_ls) as the step's last operator.")
json.dump(d, open(dst, "w"), indent=1)
