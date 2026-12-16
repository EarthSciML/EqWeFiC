#!/usr/bin/env python3
"""Write synthetic wrfchemi_00z_d01 / wrfchemi_12z_d01 for the chem170 emissions capture.

The em_scm_xy column has no emission inventory, so this writes the two 12-hour
files WRF-Chem reads with io_style_emissions = 1 (one frame per hour), carrying
every field of the emiss_opt = 4 (ecbmz_mosaic) package on the 2 x 2 mass grid,
kemit = 1.  Values are a plausible suburban surface source, each species given
a DISTINCT base rate so that a mis-mapped species is caught by a test, times a
diurnal factor that differs at every hour (so each hourly reread is visible).

Units are WRF's own (Registry/registry.chem): gases mol km-2 hr-1, aerosols
ug m-2 s-1 (written "ug/m3 m/s").  This is a test forcing, not an inventory.

  python3 make_wrfchemi.py <wrfinput_d01> <outdir>
"""
import math
import sys

import netCDF4 as nc
import numpy as np

GAS = {  # mol km-2 hr-1
    "E_ISO": 0.7, "E_SO2": 31.0, "E_NO": 103.0, "E_NO2": 11.0, "E_CO": 1009.0,
    "E_ETH": 5.3, "E_HC3": 29.0, "E_HC5": 15.5, "E_HC8": 4.9, "E_XYL": 6.1,
    "E_OL2": 9.7, "E_OLT": 4.6, "E_OLI": 2.9, "E_TOL": 8.3, "E_CSL": 1.1,
    "E_HCHO": 3.2, "E_ALD": 2.2, "E_KET": 1.9, "E_ORA2": 0.95, "E_NH3": 21.0,
    "E_CH3OH": 5.2, "E_C2H5OH": 2.3,
}
AER = {  # ug m-2 s-1
    "E_PM25I": 0.0107, "E_PM25J": 0.0513, "E_ECI": 0.0051, "E_ECJ": 0.0203,
    "E_ORGI": 0.0099, "E_ORGJ": 0.0411, "E_SO4I": 0.0021, "E_SO4J": 0.0097,
    "E_NO3I": 0.0011, "E_NO3J": 0.0049, "E_SO4C": 0.0023, "E_NO3C": 0.0012,
    "E_ORGC": 0.0047, "E_ECC": 0.0013, "E_PM_10": 0.0487,
}


def diurnal(h):
    """Factor at UTC hour h: a day-peaking cycle plus a per-hour offset."""
    return 1.0 + 0.5 * math.sin(2.0 * math.pi * (h - 8) / 24.0) + 0.01 * h


def write(wrfinput, path, hours, date):
    src = nc.Dataset(wrfinput)
    ny, nx = len(src.dimensions["south_north"]), len(src.dimensions["west_east"])
    out = nc.Dataset(path, "w", format="NETCDF3_64BIT_OFFSET")
    out.createDimension("Time", None)
    out.createDimension("DateStrLen", 19)
    out.createDimension("west_east", nx)
    out.createDimension("south_north", ny)
    out.createDimension("emissions_zdim", 1)
    for a in src.ncattrs():
        out.setncattr(a, src.getncattr(a))
    times = out.createVariable("Times", "S1", ("Time", "DateStrLen"))
    for i, h in enumerate(hours):
        times[i] = nc.stringtochar(np.array([f"{date}_{h:02d}:00:00"], "S19"))
    for table, units in ((GAS, "mol km^-2 hr^-1"), (AER, "ug/m3 m/s")):
        for name, base in table.items():
            v = out.createVariable(name, "f4", ("Time", "emissions_zdim", "south_north", "west_east"))
            v.FieldType = np.int32(104)
            v.MemoryOrder = "XYZ"
            v.description = "EMISSIONS"
            v.units = units
            v.stagger = ""
            v.coordinates = "XLONG XLAT"
            for i, h in enumerate(hours):
                v[i] = np.full((1, ny, nx), base * diurnal(h), dtype=np.float32)
    out.close()
    src.close()


if __name__ == "__main__":
    wrfinput, outdir = sys.argv[1], sys.argv[2]
    write(wrfinput, f"{outdir}/wrfchemi_00z_d01", range(0, 12), "1997-06-20")
    write(wrfinput, f"{outdir}/wrfchemi_12z_d01", range(12, 24), "1997-06-20")
