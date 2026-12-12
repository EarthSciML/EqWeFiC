"""PR B: section moving as its own step after ASTEM, driven by the growth ASTEM gave each section over its step."""
import json, sys
P = sys.argv[1]
d = json.load(open(P))
ix = lambda *a: {"op": "index", "args": list(a)}

# 1. the second mount of section moving, driven by the step's growth
mods = {}
for k, x in d['models'].items():
    mods[k] = x
    if k == 'SecMove':
        mods['SecMoveStep'] = json.loads(json.dumps(x))
d['models'] = mods
m = d['models']['Aerosol']
v = m['variables']

def ins_after(dct, key, new):
    out = {}
    for k, x in dct.items():
        out[k] = x
        if k == key:
            out.update(new)
    return out

v['dq_ms']['description'] = ("Coupling target: SecMoveStep.dq_dt, section moving's transfer between sections of the quantities it carries "
    "with the particle volume (the ten components, then the hysteresis water, then the water), driven by the growth ASTEM gave each section over its step (dvdt_grown).")
v['dnum_ms']['description'] = ("Coupling target: SecMoveStep.dnum_dt, section moving's number transfer between sections, driven by the growth ASTEM gave each section over its step (dvdt_grown).")
v['dr_secmove']['description'] = ("Section moving's transfer of each component between sections (SecMoveStep.dq_dt, its first ten quantities, which are the "
    "components in MOSAIC's order), driven by the growth ASTEM gave each section over its step (dvdt_grown): MOSAIC's move_sections, which aerchemistry "
    "calls once after each level's ASTEM step with that step's growth (drymass_aftgrow/drydens_aftgrow - drymass_pregrow/drydens_pregrow), written as "
    "the rate of section_moving.esm (the dt -> 0 limit of the remap) with the step's mean growth rate. It is its own process after ASTEM, not part of "
    "ASTEM's tendency. Summed over the sections of a level it is zero: it moves, it does not create.")
v['dn_secmove']['description'] = "Section moving's number transfer between sections (SecMoveStep.dnum_dt), driven by the growth ASTEM gave each section over its step, as dr_secmove is."
newv = {
  "r_grown": {"type": "parameter", "units": "mol/mol", "shape": ["lev", "bin", "comp"], "default": 0.0,
    "description": ("What ASTEM's condensation and evaporation changed each section's components by over the ASTEM step that section moving "
      "follows (mol per mol of air): move_sections' growth from drymass_pregrow to drymass_aftgrow, as composition. A run gives it as "
      "the increment of r over its ASTEM node (EarthSciIntegrator spec/run-config.md section 4.12, uses_increment), so the growth is the whole "
      "step's however ASTEM sub-steps it; 0 (no growth, no transfer) otherwise.")},
  "dt_grown": {"type": "parameter", "units": "s", "default": 60.0,
    "description": ("The time over which r_grown accumulated, the ASTEM step (dtchem; WRF's chemdt = 1 min here): section moving's growth rate "
      "is r_grown's volume over it. A run binds it to the section-moving node's interval, which is the ASTEM node's.")},
  "dvol_dry": {"type": "parameter", "units": "m^3/nmol", "shape": ["gas"],
    "description": "Coupling target: Join.dvol_dry, the dry volume (cm3/cm3) one nmol/m3 of each condensing gas adds when it condenses (its species' mw_aer/dens_aer plus its charge-balance H+, times 1e-15), the same Join's dvdt reads."},
  "dvdt_grown": {"type": "unknown", "units": "cm^3/(mol*s)", "shape": ["lev", "bin"],
    "description": ("The mean rate at which each section's dry volume per mol of air grew over the ASTEM step: the volume r_grown adds, each condensing "
      "gas's share (nu maps it to the component it became) in nmol/m3 (r_grown conv1a) times dvol_dry, per mol of air (/cair), over dt_grown. "
      "This is Join.dvdt with ASTEM's rate daer replaced by its mean over the step, (r_grown conv1a)/dt_grown: the growth move_sections receives, "
      "vol_dry_a after ASTEM less vol_dry_a before it, per cair_mol_cc.")},
}
v = ins_after(v, "dn_secmove", newv)
m['variables'] = v
eq = {"lhs": "dvdt_grown", "rhs": {"op": "faq", "output_idx": ["k", "b"], "args": [],
      "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}},
      "expr": {"op": "/", "args": [
          {"op": "*", "args": [
              {"op": "faq", "output_idx": [], "args": [], "ranges": {"g": {"from": "gas"}, "c": {"from": "comp"}}, "reduce": "+",
               "expr": {"op": "*", "args": [ix("dvol_dry", "g"), ix("nu", "c", "g"), ix("r_grown", "k", "b", "c")]}},
              ix("conv1a", "k")]},
          {"op": "*", "args": [ix("cair", "k"), "dt_grown"]}]}}}
eqs = []
for e in m['equations']:
    eqs.append(e)
    if e['lhs'] == 'dn_secmove':
        eqs.append(eq)
m['equations'] = eqs

# 2. couplings: SecMoveStep's inputs (as chem170_join wires SecMove's, the growth from Aerosol), its outputs to Aerosol
cs = []
for c in d['coupling']:
    if c.get('from') == 'SecMove.dq_dt' and c.get('to') == 'Aerosol.dq_ms':
        c['from'] = 'SecMoveStep.dq_dt'
        c['description'] = "section moving's transfer of the volume-carried quantities, driven by the ASTEM step's growth"
    if c.get('from') == 'SecMove.dnum_dt' and c.get('to') == 'Aerosol.dnum_ms':
        c['from'] = 'SecMoveStep.dnum_dt'
        c['description'] = "section moving's number transfer, driven by the ASTEM step's growth"
    cs.append(c)
    if c.get('to') == 'Aerosol.dnum_ms':
        cs += [
          {"type": "variable_map", "from": "Aerosol.n", "to": "SecMoveStep.num", "transform": "param_to_var", "description": "section moving after ASTEM: the section number, the state"},
          {"type": "variable_map", "from": "Join.q_ms", "to": "SecMoveStep.q", "transform": "param_to_var", "description": "section moving after ASTEM: the volume-carried quantities"},
          {"type": "variable_map", "from": "Join.drymass", "to": "SecMoveStep.drymass", "transform": "param_to_var", "description": "section moving after ASTEM: the dry mass"},
          {"type": "variable_map", "from": "Join.drydens", "to": "SecMoveStep.drydens", "transform": "param_to_var", "description": "section moving after ASTEM: the dry density"},
          {"type": "variable_map", "from": "Aerosol.dvdt_grown", "to": "SecMoveStep.dvdt", "transform": "param_to_var", "description": "section moving after ASTEM: the growth ASTEM gave each section over its step"},
          {"type": "variable_map", "from": "Join.dvol_dry", "to": "Aerosol.dvol_dry", "transform": "param_to_var", "description": "the dry volume each condensing gas adds"},
        ]
assert sum(1 for c in cs if c.get('from') == 'SecMoveStep.dq_dt') == 1 and sum(1 for c in cs if c.get('to') == 'SecMoveStep.dvdt') == 1
d['coupling'] = cs

# 3. document description
s = d['metadata']['description']
i = s.index(" dr_secmove and dn_secmove are section moving's")
j = s.index("Section moving's transfer of the hysteresis water")
s = s[:i] + (" dr_secmove and dn_secmove are SECTION MOVING, its own process after ASTEM (2026-12-07, the user's decision, replacing D168's "
  "simultaneous form): MOSAIC's aerchemistry calls move_sections once after each level's ASTEM step, with the growth of that whole step "
  "(drymass and drydens before and after it). A second mount of section_moving.esm, SecMoveStep, gives that transfer: its rate is "
  "section_moving.esm's (the dt -> 0 limit of the remap) driven by Aerosol.dvdt_grown, the mean dry-volume growth rate over the step, "
  "formed from r_grown, what ASTEM changed the components by over the step, and dt_grown, the step. A run binds r_grown to the increment of r "
  "over its ASTEM node and dt_grown to the section-moving node's interval (EarthSciIntegrator spec/run-config.md sections 4.12 and 4.4), "
  "and runs SecMoveStep's terms as their own node after ASTEM; with r_grown at its default of 0 section moving moves nothing. The mount "
  "SecMove that chem170_join wires (driven by ASTEM's rate at the state, Join.dvdt) stays, for Join.dr_dt in couplings/chem170_column.esm, "
  "but no longer reaches this state. Integrated with ASTEM's growth at the state inside the ASTEM leaf, section moving drove nitrate, "
  "chloride, sulfate and number negative in the linearized ASTEM step (down to -3e-10 mol/mol of sulfate in a 50-step run). ") + s[j:]
d['metadata']['description'] = s
open(P, 'w').write(json.dumps(d, indent=2, ensure_ascii=False) + "\n")
print('ok')
