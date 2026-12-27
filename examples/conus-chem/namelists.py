"""Write this example's namelists for one grid spacing from those of examples/conus36.

The area (4500 x 3060 km), the layers and the physics are conus36's. What changes with the spacing is the number of
cells and the time step: by default the longest that is at most 5 s per km of spacing and divides the half hour
between two radiation calls. With --chem the &chem group of namelist.chem is added.
"""
import argparse
from pathlib import Path
import re

CONUS36 = Path(__file__).resolve().parents[1] / "conus36"
WIDTH_KM, HEIGHT_KM = 4500, 3060


def put(text, group, **values):
    """Set values in a namelist group, adding the names the group does not have."""
    head, body, tail = re.search(rf"(.*?^\s*&{group}\s*\n)(.*?)(^\s*/.*)", text, re.S | re.M).groups()
    for name, value in values.items():
        line = f" {name:<24} = {value},\n"
        body, n = re.subn(rf"^\s*{name}\s*=.*\n", line, body, flags=re.M)
        body += "" if n else line
    return head + body + tail


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--dx-km", type=int, required=True)
    p.add_argument("--time-step", type=int, default=0, help="s (0: from the spacing)")
    p.add_argument("--chem", type=Path, help="the &chem group; without it the run has no chemistry")
    p.add_argument("--chem-minutes", type=float, default=0, help="chemistry step (0: every time step)")
    p.add_argument("--minutes", type=int, default=1440)
    p.add_argument("--history-s", type=int, default=3600)
    p.add_argument("--tile", type=int, default=0, help="tiles of N x N columns (0: one tile)")
    p.add_argument("what", choices=["wps", "wrf", "show"])
    p.add_argument("out", type=Path, nargs="?")
    a = p.parse_args()
    nx, ny = WIDTH_KM // a.dx_km, HEIGHT_KM // a.dx_km
    dt = a.time_step or next(d for d in range(5 * a.dx_km, 0, -1) if 1800 % d == 0)
    if a.what == "show":
        print(f"{nx} x {ny} columns, time step {dt} s")
        return
    cells = dict(e_we=nx + 1, e_sn=ny + 1, dx=1000 * a.dx_km, dy=1000 * a.dx_km)
    if a.what == "wps":
        text = put((CONUS36 / "wps/namelist.wps").read_text(), "geogrid", **cells)
    else:
        text = put((CONUS36 / "namelist.input").read_text(), "domains", time_step=dt, **cells)
        text = put(text, "time_control", run_minutes=a.minutes, history_interval_s=a.history_s)
        if a.tile:
            text = put(text, "domains", tile_sz_x=a.tile, tile_sz_y=a.tile)
        if a.chem:
            text = put(text, "time_control", auxinput5_inname='"wrfchemi_<hr>z_d<domain>"', auxinput5_interval_m=60,
                       frames_per_auxinput5=12, io_form_auxinput5=2)
            text += put(a.chem.read_text(), "chem", chemdt=a.chem_minutes)
    a.out.write_text(text)


if __name__ == "__main__":
    main()
