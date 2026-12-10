"""Mutation check: python3 mutate.py <tree> <mutation>; edits one equation of <tree> (a copy of the worktree)."""
import json, sys
from pathlib import Path
T = Path(sys.argv[1]); M = sys.argv[2]
MUT = {
  'keep_acids': ('components/aerosol/mosaic/conform_electrolytes.esm', 'MosaicConformElectrolytes', 'keep_acids', '"form_jp", 1.5', '"form_jp", 2.5'),
  'keep_acids_total': ('components/aerosol/mosaic/conform_electrolytes.esm', 'MosaicConformElectrolytes', 'keep_acids', '"form_jp", 1.5', '"form_jp", 3.5'),
  'caco3_liquid': ('components/aerosol/mosaic/conform_electrolytes.esm', 'MosaicConformElectrolytes', 'caco3_p', '0.0, "ca_p4"', '"ca_p4", "ca_p4"'),
  'df_hcl_case3': ('components/aerosol/mosaic/astem_solid_surface_equilibrium.esm', 'MosaicAstemSolidSurfaceEquilibrium', 'df_hcl', '{"op": "neg", "args": ["cl_s"]}', '{"op": "/", "args": ["cond_hcl", "kg_hcl"]}'),
  'no_cap': ('components/aerosol/mosaic/astem_rate_assembly.esm', None, 'daer', '"flux_s_capped"', '"flux_s"'),
  'alpha_one': ('components/aerosol/mosaic/astem_rate_assembly.esm', None, 'alpha_s', '"op": "min"', '"op": "max"'),
  'n_evap_one': ('components/aerosol/mosaic/astem_rate_assembly.esm', None, 'n_evap_s', '"reduce": "+"', '"reduce": "max"'),
  'fe_jp_total': ('couplings/eqatmchem_scm_aerosol.esm', 'Aerosol', 'fe_jp', '1.0, 3.0', '3.0, 3.0'),
}
f, model, lhs, old, new = MUT[M]
p = T / f
d = json.loads(p.read_text())
m = d['models'][model] if model else next(iter(d['models'].values()))
eq = [e for e in m['equations'] if e['lhs'] == lhs]
assert len(eq) == 1, (M, len(eq))
s = json.dumps(eq[0]['rhs'])
assert s.count(old) >= 1, (M, old, s[:300])
eq[0]['rhs'] = json.loads(s.replace(old, new, 1))
p.write_text(json.dumps(d, indent=2) + '\n')
print('mutated', M, f, lhs)
