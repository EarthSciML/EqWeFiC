"""PR A: couple MOSAIC's particle emissions (EmissionsColumn.d<x>_dt) into the Aerosol state."""
import json, sys
P = sys.argv[1]
d = json.load(open(P))
m = d['models']['Aerosol']
v = m['variables']

def ins_after(dct, key, new):
    out = {}
    for k, x in dct.items():
        out[k] = x
        if k == key:
            out.update(new)
    return out

LB = ["lev", "bin"]
newv = {}
for c, name in [("so4", "SO4"), ("no3", "NO3"), ("oc", "OC"), ("bc", "BC"), ("oin", "OIN")]:
    newv[f"e_{c}"] = {"type": "parameter", "units": "ug/(kg*s)", "shape": LB,
                     "description": f"Coupling target: EmissionsColumn.d{c}_dt, emissions_driver's {name} mass tendency of each section (mosaic_addemiss: aem_{c} (dtstep/dz8w) alt in the emission layer, zero above), ug per kg of air per second."}
newv["e_num"] = {"type": "parameter", "units": "1/(kg*s)", "shape": LB,
                 "description": "Coupling target: EmissionsColumn.dnum_dt, emissions_driver's particle number tendency of each section (aem_num (dtstep/dz8w) alt in the emission layer, zero above), particles per kg of air per second."}
newv["mw_aer"] = {"type": "parameter", "units": "g/mol", "shape": ["comp"],
                  "description": "Coupling target: AerChem.mw, MOSAIC's component molar masses mw_<x>_aer in MOSAIC's component order, the mw of mapaer_tofrom_host's factaer<x> = factaernum 1.0e6 mw_<x>_aer (module_mosaic_driver.F :815-828)."}
newv["dr_emis"] = {"type": "unknown", "units": "1/s", "shape": ["lev", "bin", "comp"],
                   "description": "Particle EMISSIONS into each section's components (emissions_driver -> mosaic_addemiss, which adds aem_<x> (dtstep/dz8w) alt to chem in the emission layer before dry_dep_driver mixes it): EmissionsColumn's mass tendency of SO4, NO3, OC, BC and OIN (ug per kg of air per second) in mol/mol per second, divided by factaer<x> = factaernum ug_per_g mw_aer as mapaer_tofrom_host divides chem to form rsub. mosaic_addemiss also adds aem_cl, aem_msa, aem_co3, aem_nh4, aem_na and aem_ca, which the anthropogenic scheme sets to zero (no sea salt or dust scheme is active, seasalt_emiss_active = dust_opt = 0), so those components get none."}
newv["dn_emis"] = {"type": "unknown", "units": "1/(mol*s)", "shape": LB,
                   "description": "Particle number EMISSIONS into each section: EmissionsColumn.dnum_dt (particles per kg of air per second) per mol of air, divided by factaernum as mapaer_tofrom_host divides num_aNN."}
v = ins_after(v, "dn_mix", newv)
v["dr_dt"]["description"] = v["dr_dt"]["description"].rstrip(".") + ", and the particle emissions (dr_emis)."
v["dn_dt"]["description"] = v["dn_dt"]["description"].rstrip(".") + ", and the particle emissions (dn_emis)."
m['variables'] = v

ix = lambda *a: {"op": "index", "args": list(a)}
fan_ug = ["hp.factaernum", "hp.ug_per_g"]
by_comp = {"op": "makearray", "args": [],
           "regions": [[[1, 1]], [[2, 2]], [[3, 7]], [[8, 8]], [[9, 9]], [[10, 10]]],
           "values": [ix("e_so4", "k", "b"), ix("e_no3", "k", "b"), 0.0, ix("e_oin", "k", "b"), ix("e_oc", "k", "b"), ix("e_bc", "k", "b")]}
eq_r = {"lhs": "dr_emis", "rhs": {"op": "faq", "output_idx": ["k", "b", "c"], "args": [],
        "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}, "c": {"from": "comp"}},
        "expr": {"op": "/", "args": [ix(by_comp, "c"), {"op": "*", "args": fan_ug + [ix("mw_aer", "c")]}]}}}
eq_n = {"lhs": "dn_emis", "rhs": {"op": "faq", "output_idx": ["k", "b"], "args": [],
        "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}},
        "expr": {"op": "/", "args": [ix("e_num", "k", "b"), "hp.factaernum"]}}}
eqs = []
for e in m['equations']:
    if e['lhs'] == 'dr_dt':
        assert e['rhs']['op'] == '+'; e['rhs']['args'].append('dr_emis')
    if e['lhs'] == 'dn_dt':
        assert e['rhs']['op'] == '+'; e['rhs']['args'].append('dn_emis')
    eqs.append(e)
    if e['lhs'] == 'dn_mix':
        eqs += [eq_r, eq_n]
m['equations'] = eqs

# couplings: after the ParticleMix edges (the last edge into Aerosol.dC_mix)
new_c = []
for c, name in [("so4", "SO4"), ("no3", "NO3"), ("oc", "OC"), ("bc", "BC"), ("oin", "OIN")]:
    new_c.append({"type": "variable_map", "from": f"EmissionsColumn.d{c}_dt", "to": f"Aerosol.e_{c}", "transform": "param_to_var",
                  "description": f"the particle emissions: each section's {name} mass tendency"})
new_c.append({"type": "variable_map", "from": "EmissionsColumn.dnum_dt", "to": "Aerosol.e_num", "transform": "param_to_var",
              "description": "the particle emissions: each section's number tendency"})
new_c.append({"type": "variable_map", "from": "AerChem.mw", "to": "Aerosol.mw_aer", "transform": "param_to_var",
              "description": "the component molar masses that take the emitted mass to mixing ratios"})
cs = []
done = False
for c in d['coupling']:
    cs.append(c)
    if c.get('to') == 'Aerosol.dC_mix':
        cs += new_c; done = True
assert done
d['coupling'] = cs

# the document description
s = d['metadata']['description']
old = "THE STATE AND ITS TENDENCIES. D(r) = Aerosol.dr_dt = dr_astem + dr_secmove + dr_coag + dr_nuc + dr_mix and D(n) = Aerosol.dn_dt = dn_secmove + dn_coag + dn_nuc + dn_mix."
assert old in s
s = s.replace(old, "THE STATE AND ITS TENDENCIES. D(r) = Aerosol.dr_dt = dr_astem + dr_secmove + dr_coag + dr_nuc + dr_mix + dr_emis and D(n) = Aerosol.dn_dt = dn_secmove + dn_coag + dn_nuc + dn_mix + dn_emis.")
old2 = " dr_secmove and dn_secmove are section moving's"
assert old2 in s
s = s.replace(old2, " dr_emis and dn_emis are the PARTICLE EMISSIONS (2026-12-07): emissions_driver's MOSAIC half (mosaic_addemiss) adds aem_<x> (dtstep/dz8w) alt of each section's SO4, NO3, OC, BC, OIN and number to chem in the emission layer (kemit = 1) as the first process of the chemistry step, before dry_dep_driver mixes it; EmissionsColumn already forms those tendencies (dso4_dt ... dnum_dt, ug or particles per kg of air per second, layer 1 only), and Aerosol takes them to mol/mol and 1/mol with mapaer_tofrom_host's factors (factaernum 1.0e6 mw_<x>_aer for mass, factaernum for number). They are owned by EmissionsColumn, so a schedule runs them with the gases' emissions. Before this the emitted particles were computed and never reached the state." + old2, 1)
d['metadata']['description'] = s
open(P, 'w').write(json.dumps(d, indent=2, ensure_ascii=False) + "\n")
print("ok")
