"""Initialize the EqWeFiC WSM6 + TKE coupling from the serial quarter-shear WRF input."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import f90nml
import netCDF4
import numpy as np

REPO = Path(__file__).resolve().parents[2]
MODEL = "eqweather_wsm6_tke_ideal_split_open"
HOST = "EqWeatherDryIdealSplit"
MOIST = "EqWeatherMoistScalars"
TKE = "Tke"


def edge_mass(mass, axis):
    """WRF calc_mu_uv at an open boundary copies the adjacent mass cell."""
    edges = np.pad(mass, [(1, 1) if i == axis else (0, 0) for i in range(2)], mode="edge")
    lo, hi = [slice(None)] * 2, [slice(None)] * 2
    lo[axis], hi[axis] = slice(None, -1), slice(1, None)
    return 0.5 * (edges[tuple(lo)] + edges[tuple(hi)])


def read_initial_state(nc, nml):
    def field(name):
        # Drop Time. WRF orders axes (lev, y, x); the coupling orders them (x, y, lev).
        return np.asarray(nc[name][0], dtype=np.float64).T

    host = {name.lower(): field(name) for name in (
        "MUB", "PHB", "ALB", "PB", "C1H", "C2H", "C1F", "C2F", "RDNW", "DNW",
        "ZNW", "CF1", "CF2", "CF3", "CFN", "CFN1", "U_BASE", "V_BASE", "T_BASE", "Z_BASE",
    )}
    for name in ("RDN", "FNM", "FNP"):
        host[name.lower()] = np.append(field(name), 0.)  # unused lid slot in the interface layout
    for short, name in [("msft", "MAPFAC_M"), ("msfu", "MAPFAC_U"), ("msfv", "MAPFAC_V")]:
        for axis in ("x", "y"):
            host[short + axis] = field(name + axis.upper())
    dynamics = nml["dynamics"]
    boundary = nml["bdy_control"]
    host.update(rdx=1./nc.DX, rdy=1./nc.DY, f=field("F"), e=field("E"),
                sina=field("SINALPHA"), cosa=field("COSALPHA"),
                smdiv=dynamics["smdiv"], emdiv=dynamics["emdiv"],
                dts=nml["domains"]["time_step"] / dynamics["time_step_sound"],
                dampcoef=dynamics["dampcoef"], zdamp=dynamics["zdamp"])
    for side in ("open_xs", "open_xe", "open_ys", "open_ye"):
        host[side] = float(boundary[side])
    mu = field("MU")
    mass = host["mub"] + mu

    def layer_mass(column):
        return column[..., None] * host["c1h"] + host["c2h"]

    layers = layer_mass(mass)
    interfaces = mass[..., None] * host["c1f"] + host["c2f"]
    # These are the coupled prognostic variables advanced by the split model.
    dry = {"U": field("U") * layer_mass(edge_mass(mass, 0)) / host["msfuy"][..., None],
           "V": field("V") * layer_mass(edge_mass(mass, 1)) / host["msfvx"][..., None],
           "W": field("W") * interfaces / host["msfty"][..., None], "mu": mu, "ph": field("PH"),
           "Th": field("THM") * layers}
    species = dict(qv="QVAPOR", qc="QCLOUD", qr="QRAIN", qi="QICE", qs="QSNOW", qg="QGRAUP")
    moist = {"Q_" + name: layers * field(wrf_name) for name, wrf_name in species.items()}
    # WRF starts the 1.5-order closure from zero TKE (wrfinput carries none); the coupled TKE is mass times TKE.
    tke = {"Q_tke": np.zeros_like(layers)}
    return dry, moist, tke, host


def qualified(model, values):
    return {f"{model}.{key}": np.asarray(val).tolist() for key, val in values.items()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("wrfinput", type=Path)
    p.add_argument("namelist", type=Path)
    p.add_argument("case", type=Path)
    args = p.parse_args()
    nml = f90nml.read(args.namelist)
    time = nml["time_control"]
    end = sum(time["run_" + unit] * scale for unit, scale in
              (("days", 86400), ("hours", 3600), ("minutes", 60), ("seconds", 1)))
    with netCDF4.Dataset(args.wrfinput) as nc:
        dry, moist, tke, host = read_initial_state(nc, nml)
    dims = dict(zip(("NX", "NY", "NLEV"), dry["Th"].shape))
    initial = qualified(HOST, dry) | qualified(MOIST, moist) | qualified(TKE, tke)
    overrides = qualified(HOST, host) | qualified("Ray", {"z_base": host["z_base"]})
    sample = {"id": "quarter_ss_initial", "initial_conditions": initial, "parameter_overrides": overrides}

    config_name = MODEL + ".run.json"
    source = REPO / "couplings"
    # split_run_case writes the same component defaults and keeps the same imports as the inline tests.
    with TemporaryDirectory(dir=args.case.parent) as tmp:
        inputs = Path(tmp) / "input.json"
        inputs.write_text(json.dumps([sample], allow_nan=False))
        subprocess.run([sys.executable, REPO / "tools/split_run_case.py", source / (MODEL + ".esm"),
                        sample["id"], source / config_name, args.case, "--tests", inputs, "--end", str(end),
                        "--dt", str(nml["domains"]["time_step"])],
                       check=True)
    path = args.case / "couplings" / (MODEL + ".esm")
    doc = json.loads(path.read_text())
    for k, value in dims.items():
        doc["metaparameters"][k]["default"] = value
    path.write_text(json.dumps(doc, allow_nan=False))
    path = args.case / "couplings" / config_name
    config = json.loads(path.read_text())
    config["step"]["hit"] = ["output"]
    groups = {"3d": [f"{HOST}.{k}" for k in ("U", "V", "W", "Th", "ph")] +
                    [f"{MOIST}.{k}" for k in moist] + [f"{TKE}.{k}" for k in tke],
              "2d": [f"{HOST}.mu"]}
    config["output"] = {"stream_only": True, "sinks": [
        {"path": "../../out.zarr", "group": group, "variables": variables, "saveat": f'{time["history_interval"]} min'}
        for group, variables in groups.items()
    ]}
    path.write_text(json.dumps(config, indent=2) + "\n")


if __name__ == "__main__":
    main()
