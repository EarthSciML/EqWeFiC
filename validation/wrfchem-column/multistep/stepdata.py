"""Per-step WRF-Chem forcing and chemistry state for the multi-step EqAtmChem-SCM aerosol runs.

step_forcing(K) gives the case parameters that change from step to step, by the mapping of
EqWeFiC's tools/fill_eqatmchem_scm_tests.py, fill_cbmz_column_tests.py and
fill_mosaic_aerchem_column_tests.py (ktau K: emissions, cbmz_kpp, wetdep_ls, mosaic dumps of call K;
wesely, chem_vertmx, mosaic_drydep of call K-2; wrfout frame K).

wrf_state(K, where) gives WRF-Chem's chemistry state at ktau K:
  where = "start": chem_driver's entry (emissions dump chem_in)
          "end":   chem_driver's last process' exit (wetdep_ls dump chem_out)
as {"gas": {CBMZ name: ppmv[59]}, "r": [59, 8, 10] mol/mol, "n": [59, 8] 1/mol,
    "hysw": [59, 8], "water": [59, 8]}.

kpp_only(K, where) gives the species KPP integrates that WRF-Chem keeps outside the chem array, O1D and O3P
(module_kpp_cbmz_mosaic_interface.F: o1d, o3p), as {name: ppmv[59]} in WRF-Chem's real*4:
  where = "start": KPP's input of step K (var_in = conv * o3p);
          "end":   KPP's output of step K as WRF-Chem stores it (o3p = max(real(oconv * var_out, 4), 0)).
Nothing else in WRF-Chem changes them: in the example's run the start of every step equals, bit for bit, the end of
the step before (var_in(K) = conv(K) * o3p(K - 1)).

WRF-Chem calls dry_dep_driver (vertical mixing and dry deposition) only from ktau 3 (chem_driver.F: ktau > 2), so
the wesely, chem_vertmx and mosaic_drydep inputs exist from step 3 and step_forcing(1) and (2) leave them out.

The dumps: WRFCHEM_COLUMN_FORCING (wrfchem_paths "forcing"), if set, names one compressed file holding only the
variables read here (examples/chem-column/extract_forcing.py writes it, keyed "<process>|<call>|<variable>", with
the chem_opt = 170 species names); dump() then reads it instead of the per-call JSON dumps.
"""
import json
import sys
from functools import lru_cache

import numpy as np

from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import wrfchem_paths as P  # noqa: E402

DATA = P.data()
sys.path.insert(0, str(P.TOOLS))  # EqWeFiC's tools/ (esm_dump, fill_emissions_tests)
sys.path.insert(0, f"{DATA}/chem170_full")
from esm_dump import load  # noqa: E402
from fill_emissions_tests import pe  # noqa: E402
from wrfchem_names import KPP2CHEM, DENS2CON_A, chem_names  # noqa: E402,F401

# The WRF-Chem run of jobs/wrf_span.sh (wrfchem_paths: WRFCHEM_COLUMN_RUN): its per-call dumps and one-minute history.
# Resolved when first used, so importing this module needs no run.
DUMPS = None
WRFOUT = None
T0 = 300.0
PHOTO = {"j_o31d": 1, "j_o33p": 2, "j_no2": 3, "j_no3o": 5, "j_hno2": 6, "j_hno3": 7, "j_hno4": 8,
         "j_h2o2": 9, "j_ch2or": 10, "j_ch2om": 11}
GAS_FIELDS = ["so2", "no", "no2", "co", "eth", "hc3", "hc5", "hc8", "xyl", "ol2", "olt", "oli", "tol",
              "csl", "hcho", "ald", "ket", "ora2", "nh3", "ch3oh", "c2h5oh"]
AER_FIELDS = ["so4i", "so4j", "so4c", "no3i", "no3j", "no3c", "orgi", "orgj", "orgc", "eci", "ecj",
              "ecc", "pm25i", "pm25j", "pm_10"]
COMPS = ["so4", "no3", "cl", "co3", "nh4", "na", "ca", "oin", "oc", "bc"]
FAN = 1000.0 / 28.966
MW = None  # AerChem.mw, set by the caller from the case (component molar masses g/mol)


def fl(a):
    return [float(x) for x in np.asarray(a, dtype=float).reshape(-1, order="F")]


FIRST_DRYDEP_STEP = 3  # chem_driver.F calls dry_dep_driver when ktau > 2


@lru_cache(maxsize=1)
def _compact(path):
    """The compact forcing file and its index {(process, call): [(variable, key)]}."""
    z = np.load(path, allow_pickle=False)
    idx = {}
    for key in z.files:
        if key.count("|") == 2:
            s, call, v = key.split("|")
            idx.setdefault((s, int(call)), []).append((v, key))
    return z, idx


@lru_cache(maxsize=None)
def dump(s, call, dumps=DUMPS):
    forcing = P.get_optional("forcing") if dumps is None else None
    if forcing:
        z, idx = _compact(forcing)
        if (s, call) not in idx:
            raise KeyError(f"{forcing} has no {s} call {call}")
        return {v: (z[key][()] if z[key].ndim == 0 else z[key]) for v, key in idx[(s, call)]}
    dumps = dumps or P.dumps()
    return load(f"{dumps}/esm_dump_{s}_{call}.json")["vars"]


@lru_cache(maxsize=1)
def wrf(path=WRFOUT):
    path = path or P.wrfout()
    import netCDF4
    return netCDF4.Dataset(path)


def frame(name, S, path=WRFOUT):
    a = np.asarray(wrf(path).variables[name][S], dtype=float)
    return a[..., 0, 0] if a.ndim >= 2 else a


def step_forcing(K, dumps=DUMPS, wrfout=WRFOUT):
    k = dump("cbmz_kpp", K, dumps)
    e = dump("emissions", K, dumps)
    wl = dump("wetdep_ls", K, dumps)
    mo = dump("mosaic", K, dumps)
    assert int(e["ktau"]) == K and int(wl["ktau"]) == K and int(mo["ktau"]) == K, K
    po = {}
    for j, i in PHOTO.items():
        po[f"CBMZColumn.{j}"] = fl(np.asarray(k["jv"])[i - 1])
    ea = np.asarray(e["emis_ant"], dtype=float)
    for f in GAS_FIELDS:
        po[f"Anthro.E_{f}"] = float(ea[0, pe(f"e_{f}") - 1])
    for f in AER_FIELDS:
        po[f"Aer.E_{f}"] = float(ea[0, pe(f"e_{f}") - 1])
    q = {n: frame(n, K, wrfout) for n in ("QVAPOR", "QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP")}
    po.update({
        "EqAtmChemScm.theta_m": fl(frame("THM", K, wrfout) + T0), "EqAtmChemScm.qv": fl(q["QVAPOR"]),
        "EqAtmChemScm.qc": fl(q["QCLOUD"]), "EqAtmChemScm.qr": fl(q["QRAIN"]), "EqAtmChemScm.qi": fl(q["QICE"]),
        "EqAtmChemScm.qs": fl(q["QSNOW"]), "EqAtmChemScm.qg": fl(q["QGRAUP"]),
        "EqAtmChemScm.phi_p": fl(frame("PH", K, wrfout)), "EqAtmChemScm.w": fl(frame("W", K, wrfout)[:-1]),
        "EqAtmChemScm.mu_p": float(frame("MU", K, wrfout)), "EqAtmChemScm.mu_b": float(frame("MUB", K, wrfout)),
        "EqAtmChemScm.p_top": float(wrf(wrfout).variables["P_TOP"][K]), "EqAtmChemScm.alt_wrf": fl(e["alt"]),
        "EqAtmChemScm.gsw": float(e["gsw"]),
        "EqAtmChemScm.rainncv": float(wl["rain"]), "EqAtmChemScm.raincv": 0.0,
    })
    if K >= FIRST_DRYDEP_STEP:  # the dry-deposition hooks' call K - 2 is step K
        we = dump("wesely", K - 2, dumps)
        vx = dump("chem_vertmx", K - 2, dumps)
        dd = dump("mosaic_drydep", K - 2, dumps)
        assert int(we["ktau"]) == K and int(vx["ktau"]) == K and int(dd["ktau"]) == K, K
        po.update({
            "EqAtmChemScm.tsk": float(we["ta"]), "EqAtmChemScm.ust": float(we["ustar"]),
            "EqAtmChemScm.rmol": float(we["rmol"]), "EqAtmChemScm.exch_h": fl(vx["ekmfull"]),
            "EqAtmChemScm.znt": float(we["zntt"]), "AerChem.aer_res": float(dd["aer_res"]),
        })
    st = mosaic_split(mo, "rsub_in")
    po["Aerosol.hysw"] = st["hysw"].tolist()
    return po


def conv_of(K, dumps=DUMPS):
    """KPP's conv (molec/cm^3 per ppmv) at ktau K."""
    k = dump("cbmz_kpp", K, dumps)
    return 1e-6 * DENS2CON_A * np.asarray(k["rho_phy"], dtype=float)


def mosaic_split(mo, key):
    L = int(mo["ltot2"])
    x = np.asarray(mo[key], dtype=float)  # (L, nlev)
    x = x.T
    mp = np.asarray(mo["massptr_aer"]).reshape(10, -1, order="F") - 1  # (comp, bin)
    nump = np.asarray(mo["numptr_aer"]) - 1
    hyp = np.asarray(mo["hyswptr_aer"]) - 1
    wp = np.asarray(mo["waterptr_aer"]) - 1
    nb = mp.shape[1]
    r = np.stack([x[:, mp[:, b]] for b in range(nb)], axis=1)
    return {"r": r, "n": x[:, nump], "hysw": x[:, hyp], "water": x[:, wp]}


@lru_cache(maxsize=1)
def names():
    forcing = P.get_optional("forcing")
    if forcing:
        return [str(x) for x in _compact(forcing)[0]["chem_names"]]
    return chem_names(f"{DATA}/wrf-chem170/Registry/registry.chem")


def chem_state(chem, mw):
    """WRF chem array (lev, num_chem) -> gases in ppmv and aerosol in mol/mol, 1/mol."""
    nm = names()
    col = lambda c: chem[:, nm.index(c) + 1]
    gas = {sp: col(c) for sp, c in KPP2CHEM.items() if c in nm}
    nl = chem.shape[0]
    r = np.zeros((nl, 8, 10)); n = np.zeros((nl, 8)); h = np.zeros((nl, 8)); wa = np.zeros((nl, 8))
    for b in range(8):
        for c, cn in enumerate(COMPS):
            r[:, b, c] = col(f"{cn}_a{b+1:02d}") / (FAN * 1e6 * mw[c])
        n[:, b] = col(f"num_a{b+1:02d}") / FAN
        h[:, b] = col(f"hysw_a{b+1:02d}") / (FAN * 1e6 * 18.016)
        wa[:, b] = col(f"water_a{b+1:02d}") / (FAN * 1e6 * 18.016)
    return {"gas": gas, "r": r, "n": n, "hysw": h, "water": wa}


def wrf_state(K, where, mw, dumps=DUMPS):
    if where == "start":
        chem = np.asarray(dump("emissions", K, dumps)["chem_in"], dtype=float)
    elif where == "end":
        chem = np.asarray(dump("wetdep_ls", K, dumps)["chem_out"], dtype=float)
    elif where == "kpp_in":
        chem = None
    else:
        raise ValueError(where)
    return chem_state(chem, mw)


KPP_ONLY = ("O1D", "O3P")


@lru_cache(maxsize=1)
def _kpp_rows():
    from replay_column import kpp_indices  # chem170_full: the KPP species indices (raw dumps only)
    ind = kpp_indices()
    return {sp: ind[sp] - 1 for sp in KPP_ONLY}


def kpp_only(K, where, dumps=DUMPS):
    k = dump("cbmz_kpp", K, dumps)
    io = {"start": "in", "end": "out"}[where]
    conv = conv_of(K, dumps)
    out = {}
    for sp in KPP_ONLY:
        key = f"var_{io}_{sp}"
        if key in k:
            x = np.asarray(k[key], dtype=float)
        elif f"var_{io}" in k and P.get_optional("forcing") is None:
            x = np.asarray(k[f"var_{io}"], dtype=float)[_kpp_rows()[sp]]
        else:
            raise SystemExit(f"the forcing has no cbmz_kpp {key} at step {K}: it predates the oxygen atoms' start "
                             "values; extract it again (examples/chem-column: make reference)")
        out[sp] = np.maximum((x * (1.0 / conv)).astype(np.float32), 0).astype(float)
    return out
