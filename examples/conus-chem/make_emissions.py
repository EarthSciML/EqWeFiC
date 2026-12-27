"""Write made-up hourly emissions (wrfchemi_00z_d01, wrfchemi_12z_d01) for the CONUS chemistry example.

They stand in for an inventory until the example has a real one. Every field of WRF-Chem's emiss_opt = 4 package is
the suburban mix of examples/chem-column (wrf/make_wrfchemi.py) times one weight per cell, the cell's share of urban
land in geogrid's LANDUSEF. The weight is scaled so that the domain emits 14 Tg of NOx (as NO2) a year; ammonia
follows cropland instead, 4 Tg a year. Those totals are round numbers chosen for this example, not data. A cycle over
the local solar day peaks in the early afternoon at 1.5 times the mean.

  make_emissions.py <geo_em.d01.nc> <wrfinput_d01> <outdir>
"""
from pathlib import Path
import sys

import netCDF4 as nc
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chem-column/wrf"))
from make_wrfchemi import AER, GAS  # noqa: E402

URBAN, CROPS = 13, (12, 14)  # MODIS categories: urban; croplands, cropland/natural mosaic
NOX_TG, NH3_TG, HOURS = 14.0, 4.0, 8760.0


def main():
    geo, wrfinput, outdir = sys.argv[1:4]
    with nc.Dataset(geo) as g:
        use = np.asarray(g["LANDUSEF"][0], float)
        lon = np.asarray(g["XLONG_M"][0], float)
        area = g.DX * g.DY / 1e6 / np.asarray(g["MAPFAC_M"][0], float) ** 2  # km2
    urban, crops = use[URBAN - 1], sum(use[c - 1] for c in CROPS)
    # mol km-2 h-1 for the gases; the aerosol keeps its ratio to NOx in the suburban mix
    weight = urban * (NOX_TG * 1e12 / 46.0 / HOURS) / ((GAS["E_NO"] + GAS["E_NO2"]) * np.sum(urban * area))
    nh3 = crops * (NH3_TG * 1e12 / 17.0 / HOURS) / np.sum(crops * area)
    print(f"weight of the suburban mix: median {np.median(weight):.3g}, largest {weight.max():.3g}; "
          f"{np.count_nonzero(weight == 0)} of {weight.size} cells have none")

    src = nc.Dataset(wrfinput)
    date = src["Times"][0].tobytes().decode()[:10]
    ny, nx = weight.shape
    for first in (0, 12):
        out = nc.Dataset(f"{outdir}/wrfchemi_{first:02d}z_d01", "w", format="NETCDF3_64BIT_OFFSET")
        for name, size in (("Time", None), ("DateStrLen", 19), ("west_east", nx), ("south_north", ny),
                           ("emissions_zdim", 1)):
            out.createDimension(name, size)
        for a in src.ncattrs():
            out.setncattr(a, src.getncattr(a))
        times = out.createVariable("Times", "S1", ("Time", "DateStrLen"))
        for i in range(12):
            times[i] = nc.stringtochar(np.array([f"{date}_{first + i:02d}:00:00"], "S19"))
        cycle = np.stack([1.0 + 0.5 * np.sin(2 * np.pi * (first + i + lon / 15.0 - 8.0) / 24.0) for i in range(12)])
        for table, units in ((GAS, "mol km^-2 hr^-1"), (AER, "ug/m3 m/s")):
            for name, base in table.items():
                v = out.createVariable(name, "f4", ("Time", "emissions_zdim", "south_north", "west_east"))
                v.setncatts({"FieldType": np.int32(104), "MemoryOrder": "XYZ", "description": "EMISSIONS",
                             "units": units, "stagger": "", "coordinates": "XLONG XLAT"})
                v[:] = (cycle * (nh3 if name == "E_NH3" else base * weight))[:, None].astype("f4")
        out.close()


if __name__ == "__main__":
    main()
