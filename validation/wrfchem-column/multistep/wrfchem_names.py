"""WRF-Chem chem_opt = 170 names and constants the drivers need, without EqWeFiC's data directory.

The same values as data/eqwefic/chem170_full/replay_column.py (which the cluster's data directory holds):

  KPP2CHEM     CBM-Z (KPP) species name -> WRF-Chem chem species name (module_kpp_cbmz_mosaic_interface.F:300-365)
  DENS2CON_A   KPP's dens2con_a = 1e-3 (1/mwair) navgdro, a default-real PARAMETER (module_wkppc_constants.F),
               evaluated in real32 as WRF-Chem does
  chem_names   the chem_opt = 170 species, in chem's order, from a WRF source's Registry/registry.chem
"""
import numpy as np

F = np.float32
DENS2CON_A = float(F(F(1e-3) * F(F(1.0) / F(28.97))) * F(6.022e23))
KPP2CHEM = dict(
    H2SO4='sulf', HNO3='hno3', HCl='hcl', NH3='nh3', NO='no', NO2='no2', NO3='no3', N2O5='n2o5',
    HONO='hono', HNO4='hno4', O3='o3', OH='ho', HO2='ho2', H2O2='h2o2', CH4='ch4', CO='co',
    SO2='so2', C2H6='eth', CH3O2='ch3o2', ETHP='ethp', HCHO='hcho', CH3OH='ch3oh', ANOL='c2h5oh',
    CH3OOH='op1', ETHOOH='op2', ALD2='ald', HCOOH='ora1', RCOOH='ora2', C2O3='c2o3', PAN='pan',
    PAR='par', AONE='ket', MGLY='mgly', C2H4='ol2', OLET='olt', OLEI='oli', TOL='tol', XYL='xyl',
    CRES='csl', TO2='to2', CRO='cro', OPEN='open', ONIT='onit', ROOH='op3', RO2='ro2', ANO2='ano2',
    NAP='nap', XO2='xo2', XPAR='xpar', ISOP='iso', ISOPRD='isoprd', ISOPP='isopp', ISOPN='isopn',
    ISOPO2='isopo2', ARO1='aro1', ARO2='aro2', ALK1='alk1', OLE1='ole1', API1='api1', API2='api2',
    LIM1='lim1', LIM2='lim2', API='api', LIM='lim')


def chem_names(registry):
    """The chem_opt = 170 package's species from a Registry/registry.chem."""
    for line in open(registry):
        if line.startswith("package") and "chem_opt==170" in line:
            return line.split()[-1].split(":", 1)[1].split(",")
    raise SystemExit(f"{registry}: no chem_opt==170 package")
