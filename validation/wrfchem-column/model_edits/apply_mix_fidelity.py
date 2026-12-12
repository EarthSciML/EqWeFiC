#!/usr/bin/env python3
"""WRF-Chem-rule fidelity of the mixing step and of conform's carbonate (2026-12-10): patch a couplings directory.

  apply_mix_fidelity.py <couplings dir> [--compact <tools dir with esm_compact_json.py>]

Edits (idempotent; the same edits as EqWeFiC branch wrfrule-mix-fidelity):
  eqatmchem_scm_aerosol.esm, model Aerosol
    - conform_co3, fe_co3: Conform.co3 and FormElec.co3 (coupled); r_conformed and r_formed write carbonate
      (comp 4) from them, as conform_electrolytes / form_electrolytes leave aer(ico3_a, jtotal) = CaCO3 and
      mapaer_tofrom_host writes it back to chem.
    - epsilc_mass (1e-16 ug/kg), epsilc_num (1e-16 1/kg), mix_floor (0): dry_dep_driver's max(epsilc, chem).
      r_mixfloor, n_mixfloor: the state floored at every level but the top (the values dry_dep_driver writes
      back for kts..kte-1), the sources of a run's mix_floor map before and after mixing. With mix_floor = 1
      the packed mixing input (mixing_ratio) is floored at the top level, whose value vertmx reads but which
      dry_dep_driver does not write back.
  cbmz_column.esm, model CBMZColumn
    - epsilc_gas (1e-16 ppmv), mix_floor (0); <G>_mixfloor = max(epsilc_gas conv, G) below the top for each of
      the 64 mixed gases; mixing_ratio floored at the top level when mix_floor = 1.
"""
import json
import sys
from pathlib import Path

COMPS = ["SO4", "NO3", "Cl", "CO3", "NH4", "Na", "Ca", "OIN", "OC", "BC"]


def ix(*a):
    return {"op": "index", "args": list(a)}


def op(o, *a):
    return {"op": o, "args": list(a)}


def faq(idx, ranges, expr):
    return {"op": "faq", "output_idx": idx, "args": [], "ranges": {k: {"from": v} for k, v in ranges}, "expr": expr}


def eps_r(c):
    """epsilc in r's units for component c (literal int or index name): ug/kg / (factaernum ug_per_g mw)."""
    return op("/", "epsilc_mass", op("*", op("*", "hp.factaernum", "hp.ug_per_g"), ix("mw_aer", c)))


EPS_N = op("/", "epsilc_num", "hp.factaernum")


def top_floor(x, eps):
    """x at every level but the top; at the top max(eps, x) when mix_floor = 1."""
    return op("ifelse", op(">=", "k", "NLEV"), op("ifelse", op(">", "mix_floor", 0.5), op("max", eps, x), x), x)


def replace(o, old, new):
    if o == old:
        return new
    if isinstance(o, dict):
        return {k: replace(v, old, new) for k, v in o.items()}
    if isinstance(o, list):
        return [replace(v, old, new) for v in o]
    return o


def eqn(m, lhs):
    return next(e for e in m["equations"] if e["lhs"] == lhs)


def patch_aerosol(d):
    a = d["models"]["Aerosol"]
    V = a["variables"]
    if "r_mixfloor" in V:
        return False
    V["conform_co3"] = {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin"], "default": 0.0,
                        "description": "Coupling target: Conform.co3, the carbonate conform_electrolytes leaves, "
                        "aer(ico3_a, jtotal) = CaCO3 = the calcium no earlier salt took (zero in the sulfate-rich "
                        "domain). r_conformed writes it back, as mapaer_tofrom_host writes aer(:, jtotal) back to "
                        "chem."}
    V["fe_co3"] = {"type": "parameter", "units": "nmol/m^3", "shape": ["lev", "bin"], "default": 0.0,
                   "description": "Coupling target: FormElec.co3, the carbonate form_electrolytes leaves after an "
                   "ASTEM sub-step (CaCO3 for jp = jsolid and jtotal); r_formed writes it back."}
    V["epsilc_mass"] = {"type": "parameter", "units": "ug/kg", "default": 1e-16,
                        "description": "epsilc = 1.e-16 (module_data_radm2.F, used by dry_dep_driver): the floor "
                        "max(epsilc, chem) dry_dep_driver puts on every mixed chem species before vertmx and on the "
                        "values it writes back after it; for the aerosol masses chem is in ug per kg of air."}
    V["epsilc_num"] = {"type": "parameter", "units": "1/kg", "default": 1e-16,
                       "description": "The same epsilc for the section numbers, whose chem unit is particles per kg "
                       "of air."}
    V["mix_floor"] = {"type": "parameter", "units": "1", "default": 0.0,
                      "description": "1: floor the top level of the packed mixing input (mixing_ratio) at epsilc, "
                      "as dry_dep_driver's pblst = max(epsilc, chem) for k = kts..kte, a WRF-Chem-rule run's "
                      "setting; 0 (the default): the state as it is. The levels below the top are floored by the "
                      "run's mix_floor map (r_mixfloor, n_mixfloor) before and after mixing; the top level is not "
                      "written back by dry_dep_driver, so its floor is on vertmx's input only."}
    V["r_mixfloor"] = {"type": "unknown", "units": "mol/mol", "shape": ["lev", "bin", "comp"],
                       "description": "Map source: r with dry_dep_driver's floor, max(epsilc_mass / (factaernum "
                       "ug_per_g mw_aer), r), at every level but the top (chem(kts:kte-1) = max(epsilc, pblst)); "
                       "the top level unchanged. A WRF-Chem-rule run maps Aerosol.r to it before mixing (pblst = "
                       "max(epsilc, chem)) and after it."}
    V["n_mixfloor"] = {"type": "unknown", "units": "1/mol", "shape": ["lev", "bin"],
                       "description": "Map source: n with dry_dep_driver's floor, max(epsilc_num / factaernum, n), "
                       "at every level but the top."}
    E = a["equations"]
    E.append({"lhs": "r_mixfloor", "rhs": faq(["k", "b", "c"], [("k", "lev"), ("b", "bin"), ("c", "comp")],
              op("ifelse", op(">=", "k", "NLEV"), ix("r", "k", "b", "c"), op("max", eps_r("c"), ix("r", "k", "b", "c"))))})
    E.append({"lhs": "n_mixfloor", "rhs": faq(["k", "b"], [("k", "lev"), ("b", "bin")],
              op("ifelse", op(">=", "k", "NLEV"), ix("n", "k", "b"), op("max", EPS_N, ix("n", "k", "b"))))})
    mr = eqn(a, "mixing_ratio")["rhs"]
    vals = mr["values"]
    for i in range(10 * 8 // 8):           # regions 1-10: components
        c = i + 1
        old = ix("r", "k", "b", c)
        assert json.dumps(old) in json.dumps(vals[i]), i
        vals[i] = replace(vals[i], old, top_floor(old, eps_r(c)))
    old = ix("n", "k", "b")
    assert json.dumps(old) in json.dumps(vals[10])
    vals[10] = replace(vals[10], old, top_floor(old, EPS_N))
    for lhs, src in (("r_conformed", "conform_co3"), ("r_formed", "fe_co3")):
        e = eqn(a, lhs)
        inner = e["rhs"]["expr"]
        e["rhs"]["expr"] = op("ifelse", op("==", "c", 4), op("/", ix(src, "k", "b"), ix("conv1a", "k")), inner)
    for v, s in (("r_conformed", "carbonate (comp 4) from conform_co3, "), ("r_formed", "carbonate (comp 4) from fe_co3, ")):
        if v in V and "carbonate (comp 4)" not in V[v].get("description", ""):
            V[v]["description"] = V[v].get("description", "") + " Also " + s + "as WRF-Chem writes aer(ico3_a, jtotal) back (2026-12-10)."
    d["coupling"].append({"type": "variable_map", "from": "Conform.co3", "to": "Aerosol.conform_co3",
                          "transform": "param_to_var",
                          "description": "conform_electrolytes' carbonate (CaCO3), written back by r_conformed"})
    d["coupling"].append({"type": "variable_map", "from": "FormElec.co3", "to": "Aerosol.fe_co3",
                          "transform": "param_to_var",
                          "description": "form_electrolytes' carbonate after an ASTEM sub-step, written back by r_formed"})
    md = d["metadata"]
    old = ("Nor is dry_dep_driver's floor max(epsilc, chem) on the mixed field (the gases' mixing omits it too).")
    new = ("dry_dep_driver's floor max(epsilc, chem) on the mixed field (epsilc = 1e-16 in chem's units) is "
           "Aerosol.r_mixfloor and n_mixfloor, which a WRF-Chem-rule run maps the state to before and after "
           "mixing, below the top level, and, with mix_floor = 1, the top level of the mixing input (vertmx reads "
           "it floored; dry_dep_driver does not write it back); the gases' are CBMZColumn's <G>_mixfloor.")
    assert old in md["description"]
    md["description"] = md["description"].replace(old, new) + (
        " CARBONATE (2026-12-10): conform_electrolytes and form_electrolytes overwrite aer(ico3_a, jtotal) with "
        "CaCO3, the calcium no earlier salt took, and mapaer_tofrom_host writes it back to chem; r_conformed and "
        "r_formed write it back to Aerosol.r (comp 4) from Conform.co3 and FormElec.co3. Before this the "
        "carbonate the host handed MOSAIC was never changed by it.")
    return True


def patch_cbmz(d):
    m = d["models"]["CBMZColumn"]
    V = m["variables"]
    if "epsilc_gas" in V:
        return False
    V["epsilc_gas"] = {"type": "parameter", "units": "ppmv", "default": 1e-16,
                       "description": "epsilc = 1.e-16 (module_data_radm2.F): dry_dep_driver's floor max(epsilc, "
                       "chem) on every mixed gas (chem in ppmv), before vertmx and on what it writes back."}
    V["mix_floor"] = {"type": "parameter", "units": "1", "default": 0.0,
                      "description": "1: floor the top level of the mixing input (mixing_ratio) at epsilc_gas, as "
                      "dry_dep_driver's pblst = max(epsilc, chem) for k = kts..kte (a WRF-Chem-rule run's "
                      "setting); 0 (the default): the gases as they are. Below the top the run's mix_floor map "
                      "(<G>_mixfloor) floors the state before and after mixing."}
    mr = eqn(m, "mixing_ratio")["rhs"]
    gases = []
    for i, v in enumerate(mr["values"]):
        g = v["expr"]["args"][0]["args"][0]
        gases.append(g)
        x = v["expr"]
        v["expr"] = top_floor(x, "epsilc_gas")
    for g in gases:
        V[f"{g}_mixfloor"] = {"type": "unknown", "units": V[g].get("units", "molec/cm^3"), "shape": ["lev"],
                              "description": f"Map source: {g} with dry_dep_driver's floor, max(epsilc_gas conv, "
                              f"{g}), at every level but the top; the top unchanged."}
        m["equations"].append({"lhs": f"{g}_mixfloor", "rhs": faq(["k"], [("k", "lev")], op(
            "ifelse", op(">=", "k", "NLEV"), ix(g, "k"),
            op("max", op("*", "epsilc_gas", ix("conv", "k")), ix(g, "k"))))})
    return gases


def main(argv=None):
    argv = argv or sys.argv
    cd = Path(argv[1])
    compact = None
    if "--compact" in argv:
        sys.path.insert(0, argv[argv.index("--compact") + 1])
        import esm_compact_json
        compact = esm_compact_json.dumps
    pa = cd / "eqatmchem_scm_aerosol.esm"
    d = json.load(open(pa))
    if patch_aerosol(d):
        pa.write_text(json.dumps(d, indent=2, ensure_ascii=False) + "\n")
        print("patched", pa)
    pc = cd / "cbmz_column.esm"
    d = json.load(open(pc))
    g = patch_cbmz(d)
    if g:
        pc.write_text(compact(d) + "\n" if compact else json.dumps(d, indent=2) + "\n")
        print("patched", pc, len(g), "gases")


if __name__ == "__main__":
    main()
