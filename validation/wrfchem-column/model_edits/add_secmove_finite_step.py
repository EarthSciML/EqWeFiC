#!/usr/bin/env python3
"""Add WRF-Chem's finite-step move_sections to components/aerosol/mosaic/section_moving.esm (idempotent).

usage: add_secmove_finite_step.py <eqwefic repo>
"""
import json, sys
sys.path.insert(0, sys.argv[1] + '/tools')
from esm_compact_json import dumps

R = sys.argv[1]
SM = R + '/components/aerosol/mosaic/section_moving.esm'
PAR = R + '/components/aerosol/mosaic/mosaic_movesect_parameters.esm'


def op(o, *a): return {"op": o, "args": list(a)}
def ix(a, *i): return op("index", a, *i)
def add(*a): return op("+", *a)
def sub(a, b): return op("-", a, b)
def mul(*a): return op("*", *a)
def div(a, b): return op("/", a, b)
def ife(c, a, b): return op("ifelse", c, a, b)
def AND(a, b): return op("and", a, b)
def OR(a, b): return op("or", a, b)
def le(a, b): return op("<=", a, b)
def ge(a, b): return op(">=", a, b)
def lt(a, b): return op("<", a, b)
def gt(a, b): return op(">", a, b)
def eq(a, b): return op("==", a, b)
def mn(a, b): return op("min", a, b)
def mx(a, b): return op("max", a, b)
def kj(e): return {"op": "faq", "output_idx": ["k", "j"], "args": [], "ranges": {"k": {"from": "lev"}, "j": {"from": "bin"}}, "expr": e}
def kjt(e): return {"op": "faq", "output_idx": ["k", "j", "r"], "args": [], "ranges": {"k": {"from": "lev"}, "j": {"from": "bin"}, "r": {"from": "trc"}}, "expr": e}
def ssum(var, rng, e): return {"op": "faq", "output_idx": [], "args": [], "ranges": {var: rng}, "reduce": "+", "expr": e}
def F(name): return ix(name, "k", "j")
def T(c): return eq(c, 1.0)          # a 1/0 flag is true
def flag(c): return ife(c, 1.0, 0.0)
vlo = ix("vb", "j")
vhi = ix("vb", add("j", 1))
NB = "NBIN"

doc = json.load(open(SM))
model = doc["models"]["MosaicSectionMoving"]
V = model["variables"]

doc["metaparameters"]["NCMP"] = {
    "type": "integer", "default": 10,
    "description": "Number of aerosol components among the volume-carried quantities (the first NCMP of the NTRC): MOSAIC's ten (ncomp_aer)."}
doc["index_sets"]["cmp"] = {"kind": "interval", "size": "NCMP"}

P = {
 "dt_step": dict(type="parameter", units="s", default=0.0,
   description="The finite step the growth dvdt (and dmdt) is the mean rate over -- WRF-Chem's dtchem, the ASTEM call that move_sections follows. 0 (the default): dnum_dt and dq_dt are the infinitesimal transfer rate (the dt -> 0 limit, dnum_lim and dq_lim). dt_step = h > 0: they are WRF-Chem's move_sections over that step's growth written as a rate, (moved - before)/h (dnum_step, dq_step), so one ForwardEuler step of length h from the post-growth state is move_sections exactly. A WRF-Chem-rule run binds it to the section-moving node's interval (bind_dt)."),
 "dmdt": dict(type="parameter", units="g/(mol*s)", shape=["lev", "bin"], default=0.0,
   description="Rate of change of the section's dry mass per mol of air over the step (drymass_aftgrow - drymass_pregrow)/dt_step: with dvdt, it gives move_sections' pre-growth dry mass and density from the post-growth ones. Read only when dt_step > 0."),
 "vcen": dict(type="parameter", units="cm^3", shape=["bin"],
   default=[8.827217540445742e-17, 7.061774032356594e-16, 5.649419225885275e-15, 4.51953538070822e-14, 3.615628304566576e-13, 2.892502643653261e-12, 2.3140021149226087e-11, 1.851201691938087e-10],
   description="volumcen_sect: the single-particle dry volume at each section's centre diameter (cm3, WRF's real32 values), which move_sections_initial_conform gives an empty no_aerosol section's particles."),
 "mw_cmp": dict(type="parameter", units="g/mol", shape=["cmp"],
   default=[96.06600189208984, 62.00699996948242, 35.45000076293945, 60.00699996948242, 18.04199981689453, 22.989999771118164, 40.08000183105469, 1.0, 250.0, 1.0],
   description="mw_aer of the ten components in rsub order (so4, no3, cl, co3, nh4, na, ca, oin, oc, bc; WRF's real32 values from the mosaic dump): move_sections' specmwxx, read by move_sections_initial_conform."),
 "dens_cmp": dict(type="parameter", units="g/cm^3", shape=["cmp"],
   default=[1.7999999523162842, 1.7999999523162842, 2.200000047683716, 2.5999999046325684, 1.7999999523162842, 2.200000047683716, 2.5999999046325684, 2.5999999046325684, 1.0, 1.7000000476837158],
   description="dens_aer of the ten components in rsub order: move_sections' specdensxx, read by move_sections_initial_conform."),
}
for k, v in P.items():
    V[k] = v

O = {}   # observeds: name -> (units, shape, description, rhs)
def obs(name, units, shape, desc, rhs): O[name] = (units, shape, desc, rhs)

S2 = ["lev", "bin"]
obs("num_c", "mol^-1", S2, "The section number as move_sections reads it: max(0, rsub) (it clips every rsub entry of the level at its entry).", kj(mx(F("num"), 0.0)))
obs("q_c", "mol/mol", ["lev", "bin", "trc"], "The volume-carried quantities as move_sections reads them, max(0, rsub).", kjt(mx(ix("q", "k", "j", "r"), 0.0)))
obs("active_aft", "1", S2, "1 where the post-growth section is usable (dry density in [dens_min, dens_max], dry mass above smallmassaa), else 0: move_sections_initial_conform's test.",
    kj(flag(AND(AND(ge(F("drydens"), "par.dens_min"), le(F("drydens"), "par.dens_max")), gt(F("drymass"), "par.smallmassaa")))))
obs("mass_cmp", "g/mol", S2, "Dry mass from the components alone, sum of q mw_cmp (no charge-balance H+): move_sections_initial_conform's recomputation for an unusable section.",
    kj(ssum("c", {"from": "cmp"}, mul(ix("q_c", "k", "j", "c"), ix("mw_cmp", "c")))))
obs("vol_cmp", "cm^3/mol", S2, "Dry volume from the components alone, sum of q mw_cmp/dens_cmp.",
    kj(ssum("c", {"from": "cmp"}, div(mul(ix("q_c", "k", "j", "c"), ix("mw_cmp", "c")), ix("dens_cmp", "c")))))
obs("empty", "1", S2, "1 for an unusable section whose recomputed mass is at or below smallmassbb or volume at or below smallvolbb: its density is densdefault and its number that of particles at the centre volume.",
    kj(ife(T(F("active_aft")), 0.0, flag(OR(le(F("mass_cmp"), "par.smallmassbb"), le(F("vol_cmp"), "par.smallvolbb"))))))
obs("mass_x", "g/mol", S2, "Dry mass move_sections moves (drymassxx).", kj(ife(T(F("active_aft")), F("drymass"), F("mass_cmp"))))
obs("vol_x", "cm^3/mol", S2, "Dry volume move_sections moves (dryvolxx = drymassxx/drydensxx).",
    kj(ife(T(F("active_aft")), div(F("drymass"), F("drydens")), ife(T(F("empty")), div(F("mass_cmp"), "par.densdefault"), F("vol_cmp")))))
obs("num_x", "mol^-1", S2, "Number move_sections moves (rnumbxx): conformed for an unusable section so its mean lies within its edges (or set from the centre volume when it is empty).",
    kj(ife(T(F("active_aft")), F("num_c"),
           ife(T(F("empty")), div(F("mass_cmp"), mul(ix("vcen", "j"), "par.densdefault")),
               mx(div(F("vol_cmp"), vhi), mn(div(F("vol_cmp"), vlo), F("num_c")))))))
obs("q_x", "mol/mol", ["lev", "bin", "trc"], "Quantities move_sections moves (rmassxx): the water of an unusable section is set to 0.",
    kjt(ife(AND(eq("r", "NTRC"), eq(F("active_aft"), 0.0)), 0.0, ix("q_c", "k", "j", "r"))))
obs("mass_pre", "g/mol", S2, "Pre-growth dry mass, drymass_pregrow = drymass - dmdt dt_step.", kj(sub(F("drymass"), mul(F("dmdt"), "dt_step"))))
obs("vol_pre", "cm^3/mol", S2, "Pre-growth dry volume, drymass_pregrow/drydens_pregrow = drymass/drydens - dvdt dt_step.", kj(sub(div(F("drymass"), F("drydens")), mul(F("dvdt"), "dt_step"))))
obs("active_pre", "1", S2, "1 where the pre-growth section is usable (its dry density mass_pre/vol_pre in [dens_min, dens_max] and its dry mass above smallmassaa); else it moves whole (iforce_movecenter 11).",
    kj(flag(AND(AND(ge(div(F("mass_pre"), F("vol_pre")), "par.dens_min"), le(div(F("mass_pre"), F("vol_pre")), "par.dens_max")), gt(F("mass_pre"), "par.smallmassaa")))))
obs("vbar_aft", "cm^3", S2, "Mean single-particle dry volume after growth, vol_x/num_x.", kj(div(F("vol_x"), F("num_x"))))
obs("vbar_pre", "cm^3", S2, "Mean single-particle dry volume before growth, vol_pre/num_x (move_sections pulls the post-growth number back unchanged).", kj(div(F("vol_pre"), F("num_x"))))
obs("stays_put", "1", S2, "1 for a section whose dry mass is at or below smallmassaa: nothing moves (iforce_movecenter 1).", kj(flag(le(F("mass_x"), "par.smallmassaa"))))
obs("past_top", "1", S2, "1 for a section whose mean after growth is at or above the top edge of the size range: moved whole to section NBIN (iforce_movecenter 2).",
    kj(flag(le(F("num_x"), div(F("vol_x"), ix("vb", add(NB, 1)))))))
obs("past_bottom", "1", S2, "1 for a section whose mean after growth is at or below the bottom edge of the size range: moved whole to section 1 (iforce_movecenter 3).",
    kj(flag(ge(F("num_x"), div(F("vol_x"), ix("vb", 1))))))
obs("dest_mean", "1", S2, "The section that holds the mean after growth (nnewsave(1)): j itself while the mean stays within its edges, else the section whose edges enclose it; NBIN or 1 past the ends; j for a section that stays put.",
    kj(ife(T(F("stays_put")), "j", ife(T(F("past_top")), NB, ife(T(F("past_bottom")), 1.0,
       ife(AND(ge(F("vbar_aft"), vlo), le(F("vbar_aft"), vhi)), "j",
           add(1.0, ssum("i", [1, sub(NB, 1)], ife(gt(F("vbar_aft"), ix("vb", add("i", 1))), 1.0, 0.0)))))))))
obs("in_edge_band", "1", S2, "1 for a section whose pre-growth mean lies outside its edges or within edge_band of the section's width from either edge: moved whole to dest_mean (iforce_movecenter 12, 13).",
    kj(flag(OR(le(F("num_x"), div(F("vol_pre"), sub(vhi, mul("par.edge_band", sub(vhi, vlo))))),
               ge(F("num_x"), div(F("vol_pre"), add(vlo, mul("par.edge_band", sub(vhi, vlo)))))))))
gam0 = sub(div(vhi, vlo), 1.0)
rat0 = div(F("vbar_pre"), vlo)
obs("low_triangle", "1", S2, "1 when the pre-growth mean lies in the lower third of the section (within third_tol): the number density is a triangle that vanishes at vlo + 3 (vbar_pre - vlo).",
    kj(flag(le(rat0, add(add(1.0, "par.third_tol"), div(gam0, 3.0))))))
obs("high_triangle", "1", S2, "1 when the pre-growth mean lies in the upper third (within third_tol): a triangle that vanishes at vhi + 3 (vbar_pre - vhi).",
    kj(flag(AND(eq(F("low_triangle"), 0.0), ge(rat0, add(sub(1.0, "par.third_tol"), mul(gam0, div(2.0, 3.0))))))))
obs("supp_lo", "cm^3", S2, "Lower end of the support of the pre-growth number density in the section.",
    kj(ife(T(F("high_triangle")), mx(vlo, add(vhi, mul(3.0, sub(F("vbar_pre"), vhi)))), vlo)))
obs("supp_hi", "cm^3", S2, "Upper end of the support of the pre-growth number density in the section.",
    kj(ife(T(F("low_triangle")), mn(vhi, add(vlo, mul(3.0, sub(F("vbar_pre"), vlo)))), vhi)))
gam = sub(div(F("supp_hi"), F("supp_lo")), 1.0)
obs("gamma", "1", S2, "Relative width of the support, supp_hi/supp_lo - 1.", kj(gam))
obs("slope_b", "1", S2, "Slope of the linear pre-growth number density over the support, in the support's unit coordinate z = (v - supp_lo)/(supp_hi - supp_lo): n(z) = num/(supp_hi - supp_lo) (slope_a + slope_b z), with the section's mean at vbar_pre.",
    kj(div(mul(sub(sub(div(F("vbar_pre"), F("supp_lo")), 1.0), mul(0.5, F("gamma"))), 12.0), F("gamma"))))
obs("slope_a", "1", S2, "Intercept of the linear pre-growth number density, 1 - slope_b/2 (it integrates to num).", kj(sub(1.0, mul(0.5, F("slope_b")))))
edge = lambda off: ssum("i", {"from": "bin"}, ife(eq("i", F("dest_mean")), ix("vb", add("i", off)), 0.0))
obs("cut_lo", "cm^3", S2, "Pre-growth volume that grows to the lower edge of dest_mean: its edge scaled by vbar_pre/vbar_aft (every particle of the section grows by the section's factor).",
    kj(div(mul(edge(0), F("vbar_pre")), F("vbar_aft"))))
obs("cut_hi", "cm^3", S2, "Pre-growth volume that grows to the upper edge of dest_mean.", kj(div(mul(edge(1), F("vbar_pre")), F("vbar_aft"))))
obs("all_in_dest", "1", S2, "1 when the whole support grows into dest_mean (iforce_movecenter 21, 22, 23): at the closed ends only the inner edge counts.",
    kj(flag(ife(eq(F("dest_mean"), 1.0), le(F("supp_hi"), F("cut_hi")),
                ife(eq(F("dest_mean"), NB), ge(F("supp_lo"), F("cut_lo")),
                    AND(ge(F("supp_lo"), F("cut_lo")), le(F("supp_hi"), F("cut_hi"))))))))
obs("dest_other", "1", S2, "The second section that receives part of the section (nnewsave(2)): the neighbour of dest_mean on the side the support crosses, below where it crosses dest_mean's lower edge.",
    kj(ife(eq(F("dest_mean"), 1.0), 2.0, ife(eq(F("dest_mean"), NB), sub(NB, 1), ife(lt(F("supp_lo"), F("cut_lo")), sub(F("dest_mean"), 1.0), add(F("dest_mean"), 1.0))))))
obs("z_lo", "1", S2, "Lower end of the part of the support that grows into dest_mean, in the unit coordinate.", kj(mx(div(sub(F("cut_lo"), F("supp_lo")), sub(F("supp_hi"), F("supp_lo"))), 0.0)))
obs("z_hi", "1", S2, "Upper end of the part of the support that grows into dest_mean.", kj(mn(div(sub(F("cut_hi"), F("supp_lo")), sub(F("supp_hi"), F("supp_lo"))), 1.0)))
d1 = sub(F("z_hi"), F("z_lo"))
d2 = mul(0.5, sub(op("^", F("z_hi"), 2.0), op("^", F("z_lo"), 2.0)))
d3 = div(sub(op("^", F("z_hi"), 3.0), op("^", F("z_lo"), 3.0)), 3.0)
obs("frac_num", "1", S2, "Share of the section's number that grows into dest_mean, the integral of the linear density over [z_lo, z_hi] (xferfracnum(1)).",
    kj(add(mul(F("slope_a"), d1), mul(F("slope_b"), d2))))
obs("frac_vol", "1", S2, "Share of the section's volume (and of everything carried with it) that grows into dest_mean, the integral of v times the density over [z_lo, z_hi] (xferfracvol(1)).",
    kj(mul(div(F("supp_lo"), F("vbar_pre")), add(add(mul(F("slope_a"), d1), mul(add(mul(F("slope_a"), F("gamma")), F("slope_b")), d2)), mul(mul(F("slope_b"), F("gamma")), d3)))))
whole = OR(OR(T(F("stays_put")), OR(T(F("past_top")), T(F("past_bottom")))), OR(eq(F("active_pre"), 0.0), OR(T(F("in_edge_band")), T(F("all_in_dest")))))
obs("moves_whole", "1", S2, "1 when the section goes whole to dest_mean without reconstruction (iforce_movecenter 1, 2, 3, 11, 12, 13, 21, 22, 23).", kj(flag(whole)))
obs("none_in_dest", "1", S2, "1 when the reconstruction puts no number or no volume into dest_mean: the section goes whole to dest_other (iforce_movecenter 31).",
    kj(flag(AND(eq(F("moves_whole"), 0.0), OR(le(F("frac_num"), 0.0), le(F("frac_vol"), 0.0))))))
obs("splits", "1", S2, "1 when the section is shared between dest_mean and dest_other (iforce_movecenter 0); 0 when it moves whole, including when the reconstruction puts all of it in dest_mean (iforce_movecenter 32).",
    kj(flag(AND(AND(eq(F("moves_whole"), 0.0), eq(F("none_in_dest"), 0.0)), AND(lt(F("frac_num"), 1.0), lt(F("frac_vol"), 1.0))))))
obs("dest_first", "1", S2, "The section that receives share_vol of the section's volume and share_num of its number.", kj(ife(T(F("none_in_dest")), F("dest_other"), F("dest_mean"))))
obs("share_vol", "1", S2, "Volume share to dest_first: frac_vol when the section splits, else 1.", kj(ife(T(F("splits")), F("frac_vol"), 1.0)))
obs("share_num", "1", S2, "Number share to dest_first: frac_num when the section splits, else 1.", kj(ife(T(F("splits")), F("frac_num"), 1.0)))
# the transfer, written for each receiving section m = j: what every section n gives it
def recv(per_n):
    # per_n(n) -> (amount to its first destination, amount to its second)
    def term(n):
        a, b = per_n(n)
        return add(ife(eq("j", ix("dest_first", "k", "n")), a, 0.0),
                   ife(AND(T(ix("splits", "k", "n")), eq("j", ix("dest_other", "k", "n"))), b, 0.0))
    return ssum("n", {"from": "bin"}, term("n"))
sv = lambda n: ix("share_vol", "k", n)
sn = lambda n: ix("share_num", "k", n)
obs("q_moved", "mol/mol", ["lev", "bin", "trc"], "Each section's quantities after move_sections: what stays plus what the other sections send it, each sender's share_vol to dest_first and the rest to dest_other (rmassyy).",
    kjt(recv(lambda n: (mul(sv(n), ix("q_x", "k", n, "r")), mul(sub(1.0, sv(n)), ix("q_x", "k", n, "r"))))))
obs("num_sent", "mol^-1", S2, "Each section's number after the transfer, before the final conform (rnumbyy).",
    kj(recv(lambda n: (mul(sn(n), ix("num_x", "k", n)), mul(sub(1.0, sn(n)), ix("num_x", "k", n))))))
obs("mass_moved", "g/mol", S2, "Each section's dry mass after the transfer (drymassyy).",
    kj(recv(lambda n: (mul(sv(n), ix("mass_x", "k", n)), mul(sub(1.0, sv(n)), ix("mass_x", "k", n))))))
obs("vol_moved", "cm^3/mol", S2, "Each section's dry volume after the transfer (dryvolyy).",
    kj(recv(lambda n: (mul(sv(n), ix("vol_x", "k", n)), mul(sub(1.0, sv(n)), ix("vol_x", "k", n))))))
obs("num_moved", "mol^-1", S2, "Each section's number after move_sections: the transferred number conformed so the mean lies within the section's edges, or set from the lower edge at densdefault when the section's mass is at or below smallmassbb or its volume at or below smallvolbb.",
    kj(ife(OR(le(F("mass_moved"), "par.smallmassbb"), le(F("vol_moved"), "par.smallvolbb")), div(F("mass_moved"), mul(vlo, "par.densdefault")),
           mx(div(F("vol_moved"), vhi), mn(div(F("vol_moved"), vlo), F("num_sent"))))))
obs("dnum_lim", "mol^-1/s", S2, "The infinitesimal number transfer rate (the dt -> 0 limit of move_sections).", None)
obs("dq_lim", "mol/(mol*s)", ["lev", "bin", "trc"], "The infinitesimal transfer rate of each volume-carried quantity.", None)

# rename the two D equations' lhs to the *_lim names; dnum_dt/dq_dt choose
eqs = [e for e in model["equations"] if e.get("lhs") in ("vdry", "lam") or
       (e.get("lhs") in ("dnum_dt", "dnum_lim", "dq_dt", "dq_lim") and "D" in json.dumps(e["rhs"]))]
for e in eqs:
    if e["lhs"] == "dnum_dt": e["lhs"] = "dnum_lim"
    if e["lhs"] == "dq_dt": e["lhs"] = "dq_lim"
for name, (u, s, desc, rhs) in O.items():
    V[name] = {"type": "unknown", "units": u, "shape": s, "description": desc}
    if rhs is not None:
        eqs.append({"lhs": name, "rhs": rhs})
eqs.append({"lhs": "dnum_dt", "rhs": ife(gt("dt_step", 0.0), kj(div(sub(F("num_moved"), F("num")), "dt_step")), "dnum_lim")})
eqs.append({"lhs": "dq_dt", "rhs": ife(gt("dt_step", 0.0), kjt(div(sub(ix("q_moved", "k", "j", "r"), ix("q", "k", "j", "r")), "dt_step")), "dq_lim")})
model["equations"] = eqs
# order: parameters first, then unknowns as before, new ones after
V["dnum_dt"]["description"] = ("Rate of change of the section number by transfer between sections: dnum_lim (the infinitesimal rate) when "
    "dt_step = 0, else WRF-Chem's move_sections over the step written as a rate, (num_moved - num)/dt_step.")
V["dq_dt"]["description"] = ("Rate of change of each volume-carried quantity by transfer between sections, mol per mol of air per second: "
    "dq_lim when dt_step = 0, else (q_moved - q)/dt_step.")
open(SM, "w").write(dumps(doc) + "\n")

p = json.load(open(PAR))
pv = next(iter(p["models"].values()))["variables"]
pv["smallmassbb"] = dict(type="parameter", units="g/mol", default=1.0e-30,
    description="move_sections' smallmassbb: a section whose dry mass or volume is at or below this is treated as empty when its number is conformed (move_sections_initial_conform, move_sections_apply_moves).")
pv["densdefault"] = dict(type="parameter", units="g/cm^3", default=2.0,
    description="move_sections' densdefault: the dry density an empty section's number is conformed with.")
pv["edge_band"] = dict(type="parameter", units="1", default=0.01,
    description="move_sections_calc_masnumadvect's edge band: a section whose pre-growth mean lies within this fraction of its width from an edge is moved whole (iforce_movecenter 12, 13). The infinitesimal-rate form holds the same band in its EarthSciDiscretizations rules.")
pv["third_tol"] = dict(type="parameter", units="1", default=1.0e-4,
    description="move_sections_calc_masnumadvect's tolerance on the lower- and upper-third tests (1.0001, 0.9999). The infinitesimal-rate form holds it in its EarthSciDiscretizations rules.")
pass
print("ok")
