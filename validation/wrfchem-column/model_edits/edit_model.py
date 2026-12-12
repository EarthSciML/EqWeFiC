"""ASTEM's non-volatile stage as its own component, and WRF-Chem's per-gas semi-implicit
update of the semi-volatile gases as a rate over the sub-step (EqWeFiC branches
astem-non-volatiles and astem-per-gas-update, stacked on substep-form-electrolytes, #65).

usage: python3 edit_model.py <dir> [--part nonvol|pergas|all]

<dir> is an EqWeFiC checkout or a case copied from one (components/aerosol/mosaic/ and
couplings/). #65's edits (add_substep_form_electrolytes.py: Rates.dt_sub, flux_s_capped) must
already be in it. Idempotent: every edit sets a variable, an equation, a mount or a coupling
edge to its final value (text-preserving: only the edited values are rewritten), so a second
run changes nothing. Files a case does not carry are skipped.

Part "nonvol" (sulfuric acid and MSA, ASTEM_non_volatiles):
  components/aerosol/mosaic/astem_non_volatiles.esm   new component MosaicAstemNonVolatiles (written by make_nonvol.py)
  components/aerosol/mosaic/astem_rate_assembly.esm   daer: no H2SO4 or MSA (the semi-volatile gases only);
                                                       cond_nv removed
  couplings/lib/mosaic_gas_particle_processes.esm     role NonVol; Mtc.kg, Ps.state, Conform.elec -> NonVol;
                                                       Mtc.cond_rate -> Rates.cond_nv removed
  couplings/lib/chem170_join.esm                      role NonVol; Join.gas_nmol -> NonVol.gas;
                                                       NonVol.daer/dgas -> Join.daer_nv/dgas_nv
  couplings/chem170_column.esm (Join)                 daer_nv, dgas_nv, aerosol_H2SO4_nonvol, aerosol_NH3_nonvol;
                                                       aerosol_H2SO4, aerosol_NH3, dr_dt, dvdt include them; NonVol mounted
  couplings/eqatmchem_scm.esm, eqatmchem_scm_aerosol.esm, mosaic_column.esm, mosaic_astem_rates.esm
                                                       NonVol mounted and wired; Aerosol.daer_nv, dr_nonvol (aerosol)
Part "pergas" (WRF-Chem's per-gas update, WRF-rule mode):
  components/aerosol/mosaic/astem_liquid_surface_equilibrium.esm   water; heff_hno3, heff_hcl, heff_nh3
  components/aerosol/mosaic/astem_rate_assembly.esm   dt_semi, heff_*; heff, aer_l_g, semi_on, x_semi, flux_x,
                                                       kg_semi, aer_semi, gas_semi, daer_semi; daer's liquid route
  couplings/lib/mosaic_gas_particle_processes.esm     Zsr.water -> Liq.water; Liq.heff_* -> Rates.heff_*
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))  # jedit.py
import jedit as J  # noqa: E402

D = Path(sys.argv[1])
PART = sys.argv[sys.argv.index("--part") + 1] if "--part" in sys.argv else "all"
MOSAIC = D / "components/aerosol/mosaic"
NV_REF = "../components/aerosol/mosaic/astem_non_volatiles.esm"
NV_MOUNT = {"ref": NV_REF, "bindings": {"NLEV": "NLEV", "NBIN": "NBIN"}}


def op(o, *a):
    return {"op": o, "args": list(a)}


def ix(*a):
    return op("index", *a)


def ife(c, a, b):
    return op("ifelse", c, a, b)


def eq1(a, b):
    return op("==", a, b)


def faq(out, ranges, expr, reduce=None):
    d = {"op": "faq", "output_idx": out, "args": [],
         "ranges": {k: ({"from": v} if isinstance(v, str) else v) for k, v in ranges.items()}, "expr": expr}
    if reduce:
        d["reduce"] = reduce
    return d


def mk(*vals):
    return {"op": "makearray", "args": [], "regions": [[[i + 1, i + 1]] for i in range(len(vals))], "values": list(vals)}


KB = {"k": "lev", "b": "bin"}
KBG = {"k": "lev", "b": "bin", "g": "gas"}
KG = {"k": "lev", "g": "gas"}


class Doc:
    def __init__(self, p):
        self.p = p
        self.t = p.read_text()
        self.t0 = self.t

    def get(self, path):
        return J.get(self.t, path)

    def has(self, path):
        try:
            J.span(self.t, path)
            return True
        except (KeyError, IndexError):
            return False

    def set(self, path, key, value, after=None):
        self.t = J.dict_set(self.t, path, key, value, after=after)

    def delete(self, path, key):
        self.t = J.dict_del(self.t, path, key)

    def replace(self, path, value):
        self.t = J.replace(self.t, path, value)

    def set_vars(self, mpath, new, after):
        """Insert (or replace in place) variables, keeping their order after `after`."""
        prev = after
        for k, v in new.items():
            self.set(mpath + ["variables"], k, v, after=prev)
            prev = k

    def eq_index(self, mpath, lhs):
        for i, e in enumerate(self.get(mpath + ["equations"])):
            if e.get("lhs") == lhs:
                return i
        return None

    def set_eqs(self, mpath, new, after):
        """Set equations (by lhs): replace in place, or insert the missing ones after lhs `after`, in order."""
        prev = after
        for e in new:
            i = self.eq_index(mpath, e["lhs"])
            if i is not None:
                self.t = J.replace(self.t, mpath + ["equations", i], e)
            else:
                j = self.eq_index(mpath, prev)
                assert j is not None, (self.p, prev)
                self.t = J.list_insert(self.t, mpath + ["equations"], j + 1, [e])
            prev = e["lhs"]

    def del_var_eq(self, mpath, name):
        self.delete(mpath + ["variables"], name)
        i = self.eq_index(mpath, name)
        if i is not None:
            self.t = J.list_del(self.t, mpath + ["equations"], i)

    def edges(self):
        return self.get(["coupling"])

    def set_edges(self, edges, after_pred):
        """Insert edges (deduplicated on type/from/to) after the last existing edge matching after_pred."""
        key = lambda c: (c.get("type"), c.get("from"), c.get("to"))
        for c in edges:   # an edge already there takes its final value in place
            for i, x in enumerate(self.edges()):
                if key(x) == key(c) and x != c:
                    self.t = J.replace(self.t, ["coupling", i], c)
        have = {key(c) for c in self.edges()}
        new = [c for c in edges if key(c) not in have]
        if not new:
            return
        cs = self.edges()
        pos = max(i for i, c in enumerate(cs) if after_pred(c)) + 1
        self.t = J.list_insert(self.t, ["coupling"], pos, new)

    def del_edge(self, frm, to):
        for i, c in enumerate(self.edges()):
            if c.get("from") == frm and c.get("to") == to:
                self.t = J.list_del(self.t, ["coupling"], i)
                return

    def bind_role(self, lib_suffix, role, model):
        for i, c in enumerate(self.edges()):
            if c.get("type") == "coupling_import" and c.get("ref", "").endswith(lib_suffix):
                self.set(["coupling", i, "bind"], role, model)

    def mount(self, name, value, after):
        self.set(["models"], name, value, after=after)

    def save(self):
        json.loads(self.t)
        if self.t != self.t0:
            self.p.write_text(self.t)
            print("edited", self.p.relative_to(D))


LIFTED = ("Mtc.", "Liq.", "Sol.", "Mix.")   # scalar components lifted over lev x bin (x gas)


def vm(frm, to, desc):
    e = {"type": "variable_map", "from": frm, "to": to, "transform": "param_to_var"}
    if frm.startswith(LIFTED) or to.startswith(LIFTED):
        e["lifting"] = "pointwise"
    e["description"] = desc
    return e


def opt(p):
    return Doc(p) if p.exists() else None


# =============================================================== part nonvol
def part_nonvol():
    subprocess.run([sys.executable, str(HERE / "make_nonvol.py"), str(D)], check=True)

    # ---- astem_rate_assembly.esm: the semi-volatile gases only
    r = Doc(MOSAIC / "astem_rate_assembly.esm")
    M = ["models", "MosaicAstemRateAssembly"]
    r.delete(M + ["variables"], "cond_nv")
    V = r.get(M + ["variables"])
    assert "flux_s_capped" in V, "#65 (add_substep_form_electrolytes.py) must be applied first"
    d = V["daer"]
    d["description"] = (
        "Rate into each bin of the ion each semi-volatile gas condenses into (HNO3 -> NO3, HCl -> Cl, NH3 -> NH4, one nmol for one nmol), "
        "into the bin's total phase: the solid surface's rate in an all-solid bin, with an evaporating solid capped over the sub-step "
        "dt_sub (flux_s_capped; uncapped at the default dt_sub = 0), the liquid surface's in an all-liquid bin or a mixed bin without "
        "solid NH4NO3/NH4Cl (with dt_semi > 0 WRF-Chem's per-gas semi-implicit update over dt_semi, daer_semi, where ASTEM integrates "
        "the liquid), the mixed surface's in a mixed bin with them (route_mix: ASTEM_flux_mix), and zero in a bin without aerosol. "
        "Zero for H2SO4 and MSA: ASTEM_semi_volatiles integrates iv = 2..4 only, and the non-volatile gases condense in their own "
        "stage before it (ASTEM_non_volatiles, astem_non_volatiles.esm).")
    r.set(M + ["variables"], "daer", d)
    r.set_eqs(M, [{"lhs": "daer", "rhs": daer_rhs(per_gas="x_semi" in V)}], after="cond_m")
    md = r.get(["metadata", "description"])
    NOTE = ("\n\nNON-VOLATILE GASES (2026-12-07). H2SO4 and MSA are not condensed here: WRF-Chem condenses them in ASTEM_non_volatiles, "
            "once per chemistry step before the semi-volatile sub-steps, a stage of its own (astem_non_volatiles.esm, mounted beside "
            "this assembly as NonVol). daer and dgas carry the semi-volatile gases HNO3, HCl and NH3 only.")
    if NOTE.strip() not in md:
        r.replace(["metadata", "description"], md + NOTE)
    r.save()

    # ---- lib/mosaic_gas_particle_processes.esm
    lib = Doc(D / "couplings/lib/mosaic_gas_particle_processes.esm")
    lib.set(["coupling_roles"], "NonVol", {"description": "The model mounted as NonVol (astem_non_volatiles.esm): ASTEM's non-volatile stage."})
    lib.del_edge("Mtc.cond_rate", "Rates.cond_nv")
    lib.set_edges([
        vm("Mtc.kg", "NonVol.kg", "aerosolmtc's mass-transfer coefficients, which ASTEM_non_volatiles shares the condensing acids by."),
        vm("Ps.state", "NonVol.state", "jaerosolstate: the non-volatile stage condenses onto sections with aerosol only."),
        vm("Conform.elec", "NonVol.elec_t", "The total electrolytes (epercent(:, jtotal)) that decide the ammonia co-condensation."),
    ], lambda c: c.get("to", "").startswith("Rates.") or c.get("from", "").startswith("Rates."))
    lib.save()

    # ---- lib/chem170_join.esm
    jl = opt(D / "couplings/lib/chem170_join.esm")
    if jl:
        jl.set(["coupling_roles"], "NonVol", {"description": "The model mounted as NonVol in couplings/chem170_column.esm (astem_non_volatiles.esm)."})
        jl.set_edges([
            vm("Join.gas_nmol", "NonVol.gas", "ASTEM's gases (nmol/m3) at the non-volatile stage's entry."),
            vm("NonVol.daer", "Join.daer_nv", "ASTEM_non_volatiles' condensation into each section, per gas."),
            vm("NonVol.dgas", "Join.dgas_nv", "ASTEM_non_volatiles' tendency of each condensing gas."),
        ], lambda c: c.get("to") in ("Join.daer", "Join.dgas") or c.get("from") in ("Rates.daer", "Rates.dgas"))
        jl.save()

    # ---- chem170_column.esm: Join
    for name in ("chem170_column.esm",):
        c = opt(D / "couplings" / name)
        if not c:
            continue
        JM = ["models", "Join"]
        V = c.get(JM + ["variables"])
        c.set_vars(JM, {
            "daer_nv": {"type": "parameter", "units": "nmol/(m^3*s)", "shape": ["lev", "bin", "gas"], "default": 0.0,
                        "description": "NonVol.daer: ASTEM_non_volatiles' condensation into each section, per gas (H2SO4, NH3 with it, MSA)."},
            "dgas_nv": {"type": "parameter", "units": "nmol/(m^3*s)", "shape": ["lev", "gas"], "default": 0.0,
                        "description": "NonVol.dgas: ASTEM_non_volatiles' tendency of each condensing gas."},
        }, after="daer")
        c.set_vars(JM, {
            "aerosol_H2SO4_nonvol": {"type": "unknown", "units": "molec/(cm^3*s)", "shape": ["lev"],
                                     "description": "H2SO4's condensation in ASTEM's non-volatile stage: dgas_nv/conv1a * factgas * conv."},
        }, after="aerosol_H2SO4_nuc")
        c.set_vars(JM, {
            "aerosol_NH3_nonvol": {"type": "unknown", "units": "molec/(cm^3*s)", "shape": ["lev"],
                                   "description": "NH3's co-condensation with the acids in ASTEM's non-volatile stage: dgas_nv/conv1a * factgas * conv."},
        }, after="aerosol_NH3_nuc")
        V = c.get(JM + ["variables"])
        for k, s in (("aerosol_H2SO4", "H2SO4's exchange with the aerosol, the sum of ASTEM's semi-volatile condensation (aerosol_H2SO4_astem, zero since the non-volatile split), its non-volatile stage (aerosol_H2SO4_nonvol) and nucleation's uptake (aerosol_H2SO4_nuc), so that a consumer can attribute each to its process."),
                     ("aerosol_NH3", "NH3's exchange with the aerosol, the sum of ASTEM's semi-volatile condensation (aerosol_NH3_astem), its non-volatile stage's co-condensation (aerosol_NH3_nonvol) and nucleation's uptake (aerosol_NH3_nuc), so that a consumer can attribute each to its process."),
                     ("dr_dt", "Tendency of each section's component mole fractions from every MOSAIC process: the aerosol-chemistry column's dr_dt, ASTEM's daer/conv1a and its non-volatile stage's daer_nv/conv1a into SO4 (comp 1), NO3 (2), Cl (3) and NH4 (5), and section moving's transfer between sections (SecMove.dq_dt)."),
                     ("dvdt", V["dvdt"]["description"].replace("each condensing gas's daer times", "each condensing gas's daer + daer_nv (the semi-volatile and the non-volatile stage) times"))):
            v = V[k]
            v["description"] = s
            c.set(JM + ["variables"], k, v)

        def nv_flux(g):
            return faq(["k"], {"k": "lev"}, op("*", op("/", ix("dgas_nv", "k", g), ix("conv1a", "k")), "hp.factgas", ix("conv", "k")))

        def both(g):
            return op("+", ix("daer", "k", "b", g), ix("daer_nv", "k", "b", g))
        c.set_eqs(JM, [
            {"lhs": "aerosol_H2SO4", "rhs": op("+", "aerosol_H2SO4_astem", "aerosol_H2SO4_nonvol", "aerosol_H2SO4_nuc")},
            {"lhs": "aerosol_H2SO4_astem", "rhs": c.get(JM + ["equations", c.eq_index(JM, "aerosol_H2SO4_astem")])["rhs"]},
            {"lhs": "aerosol_H2SO4_nonvol", "rhs": nv_flux(1)},
        ], after="q_nh3")
        c.set_eqs(JM, [
            {"lhs": "aerosol_NH3", "rhs": op("+", "aerosol_NH3_astem", "aerosol_NH3_nonvol", "aerosol_NH3_nuc")},
            {"lhs": "aerosol_NH3_astem", "rhs": c.get(JM + ["equations", c.eq_index(JM, "aerosol_NH3_astem")])["rhs"]},
            {"lhs": "aerosol_NH3_nonvol", "rhs": nv_flux(4)},
        ], after="aerosol_HCl")
        c.set_eqs(JM, [{"lhs": "dr_dt", "rhs": faq(["k", "b", "c"], {"k": "lev", "b": "bin", "c": "comp"}, op(
            "+", ix("dr_chem", "k", "b", "c"),
            op("/", ix({"op": "makearray", "args": [], "regions": [[[1, 1]], [[2, 2]], [[3, 3]], [[4, 4]], [[5, 5]], [[6, 10]]],
                        "values": [both(1), ix("daer", "k", "b", 2), ix("daer", "k", "b", 3), 0.0, both(4), 0.0]}, "c"),
               ix("conv1a", "k")),
            ix("dq_ms", "k", "b", "c")))}], after="aerosol_NH3_nonvol")
        c.set_eqs(JM, [{"lhs": "dvdt", "rhs": faq(["k", "b"], KB, op("/", faq([], {"g": "gas"}, op(
            "*", op("+", ix("daer", "k", "b", "g"), ix("daer_nv", "k", "b", "g")), ix("dvol_dry", "g")), reduce="+"), ix("cair", "k")))}],
            after="dr_dt")
        c.save()

    # ---- mounts in every document that mounts the rate assembly
    for name in ("chem170_column.esm", "eqatmchem_scm.esm", "eqatmchem_scm_aerosol.esm", "mosaic_column.esm"):
        c = opt(D / "couplings" / name)
        if not c:
            continue
        c.mount("NonVol", NV_MOUNT, after="Rates")
        c.bind_role("lib/mosaic_gas_particle_processes.esm", "NonVol", "NonVol")
        c.bind_role("lib/chem170_join.esm", "NonVol", "NonVol")
        if name == "mosaic_column.esm":
            c.set_edges([vm("Column.gas", "NonVol.gas", "The cell's condensing gases at the non-volatile stage's entry.")],
                        lambda x: x.get("to") == "Rates.gas")
        c.save()

    # ---- eqatmchem_scm_aerosol.esm: the aerosol state takes the non-volatile stage
    a = opt(D / "couplings/eqatmchem_scm_aerosol.esm")
    if a:
        AM = ["models", "Aerosol"]
        a.set_vars(AM, {"daer_nv": {"type": "parameter", "units": "nmol/(m^3*s)", "shape": ["lev", "bin", "gas"], "default": 0.0,
                                    "description": "Coupling target: NonVol.daer, ASTEM_non_volatiles' condensation into each section per condensing gas (H2SO4, the NH3 that condenses with it, MSA)."}},
                   after="daer")
        a.set_vars(AM, {"dr_nonvol": {"type": "unknown", "units": "1/s", "shape": ["lev", "bin", "comp"],
                                      "description": "ASTEM's non-volatile stage (ASTEM_non_volatiles: sulfuric acid, and ammonia with it) into each section, as a component mixing-ratio tendency: sum over the gases of nu daer_nv/conv1a."}},
                   after="dr_astem")
        dr = a.get(AM + ["variables", "dr_dt"])
        if "dr_nonvol" not in dr["description"]:
            dr["description"] = dr["description"].replace("ASTEM's condensation (dr_astem)", "ASTEM's condensation (dr_astem) and its non-volatile stage (dr_nonvol)")
            a.set(AM + ["variables"], "dr_dt", dr)
        i = a.eq_index(AM, "dr_astem")
        e = a.get(AM + ["equations", i])
        s = json.dumps(e["rhs"]).replace('"daer"', '"daer_nv"')
        a.set_eqs(AM, [{"lhs": "dr_nonvol", "rhs": json.loads(s)}], after="dr_astem")
        i = a.eq_index(AM, "dr_dt")
        rhs = a.get(AM + ["equations", i, "rhs"])
        assert rhs["op"] == "+"
        if "dr_nonvol" not in rhs["args"]:
            args = list(rhs["args"])
            args.insert(args.index("dr_astem") + 1, "dr_nonvol")
            a.set_eqs(AM, [{"lhs": "dr_dt", "rhs": op("+", *args)}], after="dr_astem")
        a.set_edges([vm("NonVol.daer", "Aerosol.daer_nv", "ASTEM_non_volatiles' condensation into each section, per gas.")],
                    lambda x: x.get("to") == "Aerosol.daer")
        a.save()

    # ---- mosaic_astem_rates.esm
    m = opt(D / "couplings/mosaic_astem_rates.esm")
    if m:
        m.mount("NonVol", NV_MOUNT, after="AstemRates")
        m.del_edge("Mtc.cond_rate", "AstemRates.cond_nv")
        m.set_edges([
            vm("AstemRates.gas", "NonVol.gas", "The cell's condensing gases."),
            vm("Mtc.kg", "NonVol.kg", "aerosolmtc's mass-transfer coefficients."),
            vm("AstemRates.state", "NonVol.state", "jaerosolstate of each bin."),
        ], lambda x: x.get("to") == "AstemRates.kg")
        m.save()


# =============================================================== part pergas
def daer_rhs(per_gas, nonvol=True):
    """nonvol: H2SO4 and MSA are the non-volatile stage's (NonVol), not condensed here."""
    ls = op("*", ix("cond_l", "k", "b", "g"), op("-", 1.0, op("*", "skip_evaporating_liquid", ix("liquid_skip", "k", "b"))))
    liq = ls
    if per_gas:
        liq = ife(op("and", op(">", "dt_semi", 0.0), eq1(ix("semi_on", "k", "b", "g"), 1.0)), ix("daer_semi", "k", "b", "g"), ls)
    nv = 0.0 if nonvol else ife(eq1(ix("has_aer", "k", "b"), 1.0), ix("cond_nv", "k", "b", "g"), 0.0)
    return faq(["k", "b", "g"], KBG, ife(
        op("or", eq1("g", 1), eq1("g", 5)), nv,
        ife(eq1(ix("route_solid", "k", "b"), 1.0), ix("flux_s_capped", "k", "b", "g"),
            ife(eq1(ix("route_liquid", "k", "b"), 1.0), liq,
                ife(eq1(ix("route_mix", "k", "b"), 1.0), ix("cond_m", "k", "b", "g"), 0.0)))))


PERGAS_NOTE = (
    "\n\nWRF-CHEM'S PER-GAS UPDATE (dt_semi > 0; 2026-12-07). ASTEM_semi_volatiles (:5918-5975) advances each semi-volatile gas "
    "iv = HNO3, HCl, NH3 over a sub-step h on its own, with the fluxes' linearization held: the liquid of every bin it integrates "
    "(integrate(iv, jliquid) = liquid_on, cases 2-4) takes the semi-implicit (backward Euler) value aer' = (aer + h kg gas')/(1 + h kg Heff), "
    "Heff the effective Henry's constant of the flux routine (Heff aer_l is the surface concentration), every other exchange "
    "(the solid of an all-solid bin, flux_s_capped; a CaCO3 bin's acid uptake; a mixed bin's) is explicit, h flux, and the gas "
    "follows from the gas-particle total: gas' = max(0, (gas + sum_b aer_l h kg Heff/(1 + h kg Heff) - h sum_b flux)/(1 + h sum_b kg/(1 + h kg Heff))). "
    "Each gas is non-negative and so is each liquid it updates. With dt_semi = h the liquid route's rate is that update over h, "
    "daer_semi = (aer' - aer)/h = kg (gas' - Heff aer)/(1 + h kg Heff), so one Forward Euler step of h reproduces it; at h -> 0 it is "
    "the instantaneous kg (gas - surface). dt_semi = 0 (the default) keeps the instantaneous rates for an integrator's own steps. "
    "Not reproduced: the max(aer_s, 0) clip after an evaporating solid (never binding under flux_s_capped's cap, which keeps the "
    "loss within the solid's volatile part), and a mixed bin with solid NH4NO3 or NH4Cl (route_mix), whose liquid half WRF-Chem "
    "updates semi-implicitly: its combined rate cond_m is applied explicitly. The gas is updated from the bins' rates (dgas = -sum daer), "
    "so where WRF-Chem's clip binds (gas' < 0, the mass it removes) the two differ.")


def part_pergas():
    # ---- astem_liquid_surface_equilibrium.esm: the liquid surface's effective Henry's constants
    q = Doc(MOSAIC / "astem_liquid_surface_equilibrium.esm")
    LM = ["models", "MosaicAstemLiquidSurfaceEquilibrium"]
    q.set_vars(LM, {
        "water": {"type": "parameter", "units": "kg/m^3", "default": 0.0,
                  "description": "Aerosol liquid water of the bin, water_a (aerosol_water_zsr.esm), the water compute_activities' molalities are per: only Heff reads it."},
        "mol_per_nmol": {"type": "parameter", "units": "mol/nmol", "default": 9.999999717180685e-10,
                         "description": "The 1.e-9 of the flux routines' Heff (nmol -> mol), a default-REAL literal held as binary32 9.999999717180685e-10."},
    }, after="kp_nh4cl")
    w_ok = op("and", op(">", "water", 0.0), op(">", "mc_h", 0.0))
    q.set_vars(LM, {
        "heff_hno3": {"type": "unknown", "units": "1",
                      "description": "HNO3's effective Henry's constant of the liquid, ASTEM_flux_wet_case2/3/4's Heff(ihno3_g) = kel gamma_HNO3^2 [H+] 1e-9/(water K_HNO3), [H+] the bin's mc_h after its flux routine: Heff aer_l(NO3) is the surface HNO3 (sfc_hno3) in cases 2-4, the linearization ASTEM's semi-implicit liquid update holds over a sub-step. 0 without water or H+."},
        "heff_hcl": {"type": "unknown", "units": "1",
                     "description": "HCl's effective Henry's constant, Heff(ihcl_g) = kel gamma_HCl^2 [H+] 1e-9/(water K_HCl)."},
        "heff_nh3": {"type": "unknown", "units": "1",
                     "description": "NH3's effective Henry's constant, Heff(inh3_g) = kel gam_ratio 1e-9 K_w/(water [H+] K_b K_H)."},
    }, after="cond_nh3")
    q.set_eqs(LM, [
        {"lhs": "heff_hno3", "rhs": ife(w_ok, op("/", op("*", "kel_hno3", op("^", "gam_hno3", 2), "mc_h", "mol_per_nmol"), op("*", "water", "keq_hno3_gl")), 0.0)},
        {"lhs": "heff_hcl", "rhs": ife(w_ok, op("/", op("*", "kel_hcl", op("^", "gam_hcl", 2), "mc_h", "mol_per_nmol"), op("*", "water", "keq_hcl_gl")), 0.0)},
        {"lhs": "heff_nh3", "rhs": ife(w_ok, op("/", op("*", "kel_nh3", "gam_ratio", "mol_per_nmol", "k_w"), op("*", "water", "mc_h", "keq_nh3_ll", "keq_nh3_gl")), 0.0)},
    ], after="cond_nh3")
    md = q.get(["metadata", "description"])
    old = "(c) Heff, the phi relative driving forces and the integrate flags, which only steer ASTEM's integrator."
    if old in md:
        q.replace(["metadata", "description"], md.replace(old, "(c) the phi relative driving forces and the integrate flags (astem_rate_assembly.esm phi_l, liquid_on). Heff is written (heff_hno3, heff_hcl, heff_nh3): WRF-Chem's per-gas semi-implicit liquid update holds it over a sub-step (astem_rate_assembly.esm daer_semi)."))
    q.save()

    # ---- astem_rate_assembly.esm
    r = Doc(MOSAIC / "astem_rate_assembly.esm")
    M = ["models", "MosaicAstemRateAssembly"]
    V = r.get(M + ["variables"])
    assert "flux_s_capped" in V, "#65 (add_substep_form_electrolytes.py) must be applied first"
    r.set_vars(M, {
        "dt_semi": {"type": "parameter", "units": "s", "default": 0.0,
                    "description": "The sub-step h of WRF-Chem's per-gas semi-implicit update (ASTEM_semi_volatiles' dtmax). 0 (the default): the instantaneous rates. > 0: the liquid route's rate is that update over h (daer_semi), which one Forward Euler step of h reproduces; a run binds it to its ASTEM node's interval (EarthSciIntegrator run-config bind_dt, \"node\")."},
        "heff_hno3": {"type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
                      "description": "Coupling target: the liquid surface's effective Henry's constant of HNO3 (astem_liquid_surface_equilibrium.esm heff_hno3, lifted over lev x bin)."},
        "heff_hcl": {"type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
                     "description": "Coupling target: the liquid surface's effective Henry's constant of HCl (heff_hcl)."},
        "heff_nh3": {"type": "parameter", "units": "1", "shape": ["lev", "bin"], "default": 0.0,
                     "description": "Coupling target: the liquid surface's effective Henry's constant of NH3 (heff_nh3)."},
    }, after="dt_sub")
    new_obs = {
        "heff": {"type": "unknown", "units": "1", "shape": ["lev", "bin", "gas"],
                 "description": "Heff on the gas axis (0 for H2SO4 and MSA)."},
        "aer_l_g": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "bin", "gas"],
                    "description": "The liquid ion each semi-volatile gas forms (NO3, Cl, NH4) on the gas axis (0 for H2SO4 and MSA)."},
        "semi_on": {"type": "unknown", "units": "1", "shape": ["lev", "bin", "gas"],
                    "description": "1 where ASTEM's per-gas update takes the liquid semi-implicitly: a semi-volatile gas (HNO3, HCl, NH3) ASTEM integrates on the bin's liquid (liquid_on) in cases 2-4 (no solid CaCO3; case 1's acid uptake is a solid flux, explicit)."},
        "x_semi": {"type": "unknown", "units": "1", "shape": ["lev", "bin", "gas"],
                   "description": "h kg Heff where semi_on (dt_semi kg heff), else 0: the liquid's relaxation over the sub-step."},
        "flux_x": {"type": "unknown", "units": "nmol/(m^3*s)", "shape": ["lev", "bin", "gas"],
                   "description": "The exchange the per-gas update applies explicitly, h flux: an all-solid bin's capped solid flux, a liquid-route bin's rate where it is not semi-implicit (CaCO3, or skipped), a mixed bin's rate."},
        "kg_semi": {"type": "unknown", "units": "1/s", "shape": ["lev", "gas"],
                    "description": "sum2 of ASTEM_semi_volatiles: the sum over bins of kg/(1 + h kg Heff) where semi_on."},
        "aer_semi": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "gas"],
                     "description": "What the semi-implicit liquids would release at a gas of zero over the sub-step: the sum over bins of aer_l x/(1 + x), x = x_semi (WRF-Chem's sum over bins of aer_l less its sum1)."},
        "gas_semi": {"type": "unknown", "units": "nmol/m^3", "shape": ["lev", "gas"],
                     "description": "The gas at the end of the sub-step, gas' = max(0, (gas + aer_semi - h sum_b flux_x)/(1 + h kg_semi)) (ASTEM_semi_volatiles: (total_species - sum1 - sum3 - sum4)/(1 + dtmax sum2), clipped at zero)."},
        "daer_semi": {"type": "unknown", "units": "nmol/(m^3*s)", "shape": ["lev", "bin", "gas"],
                      "description": "The semi-implicit liquid update over the sub-step as a rate, (aer' - aer)/h = kg (gas' - Heff aer_l)/(1 + h kg Heff) where semi_on, aer' = (aer + h kg gas')/(1 + h kg Heff); 0 elsewhere."},
    }
    r.set_vars(M, new_obs, after="flux_s_capped")
    g234 = op("and", op(">=", "g", 2), op("<=", "g", 4))
    rl_x = op("*", op("-", 1.0, ix("semi_on", "k", "b", "g")),
              op("*", ix("cond_l", "k", "b", "g"), op("-", 1.0, op("*", "skip_evaporating_liquid", ix("liquid_skip", "k", "b")))))
    h = "dt_semi"
    r.set_eqs(M, [
        {"lhs": "heff", "rhs": faq(["k", "b", "g"], KBG, ix(mk(0.0, ix("heff_hno3", "k", "b"), ix("heff_hcl", "k", "b"), ix("heff_nh3", "k", "b"), 0.0), "g"))},
        {"lhs": "aer_l_g", "rhs": faq(["k", "b", "g"], KBG, ix(mk(0.0, ix("aer_l", "k", "b", 2), ix("aer_l", "k", "b", 3), ix("aer_l", "k", "b", 4), 0.0), "g"))},
        {"lhs": "semi_on", "rhs": faq(["k", "b", "g"], KBG, op("*", ix("liquid_on", "k", "b", "g"),
                                                               ife(op("and", g234, op("<=", ix("caco3_s", "k", "b"), 0.0)), 1.0, 0.0)))},
        {"lhs": "x_semi", "rhs": faq(["k", "b", "g"], KBG, op("*", h, ix("kg", "k", "b", "g"), ix("heff", "k", "b", "g"), ix("semi_on", "k", "b", "g")))},
        {"lhs": "flux_x", "rhs": faq(["k", "b", "g"], KBG, ife(
            eq1(ix("route_solid", "k", "b"), 1.0), ix("flux_s_capped", "k", "b", "g"),
            ife(eq1(ix("route_liquid", "k", "b"), 1.0), rl_x,
                ife(eq1(ix("route_mix", "k", "b"), 1.0), ix("cond_m", "k", "b", "g"), 0.0))))},
        {"lhs": "kg_semi", "rhs": faq(["k", "g"], KG, faq([], {"b": "bin"}, op(
            "/", op("*", ix("kg", "k", "b", "g"), ix("semi_on", "k", "b", "g")), op("+", 1.0, ix("x_semi", "k", "b", "g"))), reduce="+"))},
        {"lhs": "aer_semi", "rhs": faq(["k", "g"], KG, faq([], {"b": "bin"}, op(
            "/", op("*", ix("semi_on", "k", "b", "g"), ix("aer_l_g", "k", "b", "g"), ix("x_semi", "k", "b", "g")),
            op("+", 1.0, ix("x_semi", "k", "b", "g"))), reduce="+"))},
        {"lhs": "gas_semi", "rhs": faq(["k", "g"], KG, op("max", 0.0, op(
            "/", op("-", op("+", ix("gas", "k", "g"), ix("aer_semi", "k", "g")),
                    op("*", h, faq([], {"b": "bin"}, ix("flux_x", "k", "b", "g"), reduce="+"))),
            op("+", 1.0, op("*", h, ix("kg_semi", "k", "g"))))))},
        {"lhs": "daer_semi", "rhs": faq(["k", "b", "g"], KBG, op(
            "/", op("*", ix("semi_on", "k", "b", "g"), ix("kg", "k", "b", "g"),
                    op("-", ix("gas_semi", "k", "g"), op("*", ix("heff", "k", "b", "g"), ix("aer_l_g", "k", "b", "g")))),
            op("+", 1.0, ix("x_semi", "k", "b", "g"))))},
    ], after="flux_s_capped")
    r.set_eqs(M, [{"lhs": "daer", "rhs": daer_rhs(per_gas=True, nonvol="cond_nv" not in V)}], after="cond_m")
    md = r.get(["metadata", "description"])
    if PERGAS_NOTE.strip()[:60] not in md:
        r.replace(["metadata", "description"], md + PERGAS_NOTE)
    r.save()

    # ---- lib/mosaic_gas_particle_processes.esm
    lib = Doc(D / "couplings/lib/mosaic_gas_particle_processes.esm")
    lib.set_edges([vm("Zsr.water", "Liq.water", "The bin's water, for the liquid surface's effective Henry's constants.")],
                  lambda c: c.get("to", "").startswith("Liq."))
    lib.set_edges([
        vm("Liq.heff_hno3", "Rates.heff_hno3", "HNO3's effective Henry's constant, for the per-gas semi-implicit update."),
        vm("Liq.heff_hcl", "Rates.heff_hcl", "HCl's effective Henry's constant."),
        vm("Liq.heff_nh3", "Rates.heff_nh3", "NH3's effective Henry's constant."),
    ], lambda c: c.get("from", "").startswith("Liq.cond_") and c.get("to", "").startswith("Rates."))
    lib.save()


if PART in ("nonvol", "all"):
    part_nonvol()
if PART in ("pergas", "all"):
    part_pergas()
