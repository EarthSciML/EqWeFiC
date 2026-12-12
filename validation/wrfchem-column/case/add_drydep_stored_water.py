#!/usr/bin/env python3
"""Case-only (multi-step comparison case): dry deposition reads the stored aerosol water at the step's start, as
WRF-Chem's mosaic_drydep_driver does.

usage: add_drydep_stored_water.py <case>   (idempotent; after add_water_transfer_diag.py)

WRF-Chem's dry_dep_driver calls mosaic_drydep_driver before vertmx, at the state emissions_driver leaves, and
mosaic_drydep_1clm forms each section's wet diameter and wet density from rsub(waterptr_aer): the water WRF-Chem
carries between steps (the stored water of the previous step's ASTEM, moved by section moving and coagulation,
then transported). The mosaic_drydep dumps' rsub water equals the emissions dump's chem_in water at every step
checked (364, 390: to 1e-8, the real32 round trip).

Here dry deposition read Column.water = Aerosol.water_rsub, the phase state's water at the current state. In the
WRF-rule run config the particle mixing leaf (whose lower boundary is the deposition flux) runs before any Kelvin or
MESA solve of the step, so that water is formed with the solves' start values (Mesa.e_salt = 0: every soluble salt
dissolved), not WRF-Chem's stored water. In the coarse section 8 at level 1 (mostly dust with a little salt, a few
per cent water in WRF-Chem) this gave a larger wet diameter and about 5% more deposition than WRF-Chem, a loss of
1.2e-4 of the section per step (reset runs), which the free run accumulated at level 1.

Edit (case copy only): mosaic_aerchemistry_column.esm  Column.water_s (the lowest layer's water dry deposition
reads) = Column.water_carried(1, b), the stored water (Aerosol.water_out), instead of Column.water(1, b).
The multi-step driver must start each step's Aerosol.water_out from the carried water (msrun.py with
MSRUN_CARRY_WATER=1: WRF-Chem's start-of-step water in a reset run and at a free run's first step, then our end
water plus WRF-Chem's between-step increment); within the step, before ASTEM's first sub-step writes it, the stored
water is that start value.
"""
import json
import sys
from pathlib import Path

C = Path(sys.argv[1]) / "couplings"
p = C / "mosaic_aerchemistry_column.esm"
d = json.load(open(p))
m = d["models"]["Column"]
assert "water_carried" in m["variables"], "needs add_water_transfer_diag.py"
n = 0
for e in m["equations"]:
    if e.get("lhs") == "water_s":
        e["rhs"]["expr"]["args"][0] = "water_carried"
        n += 1
assert n == 1, n
m["variables"]["water_s"]["description"] = (
    "Lowest-layer aerosol water of each section. Dry deposition is evaluated section by section in the lowest layer "
    "only. CASE ONLY: the stored water (water_carried, Aerosol.water_out) at the step's start, as mosaic_drydep_1clm "
    "reads rsub(waterptr_aer).")
json.dump(d, open(p, "w"), indent=1)
print("ok", p)
