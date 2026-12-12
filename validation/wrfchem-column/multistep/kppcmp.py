#!/usr/bin/env python3
"""Compare gas states after the KPP step (66 x 59, molec/cm3) in units of WRF's KPP step change and of WRF's whole
chemistry step change. Helpers for gasiso.py and the reference comparisons.

  kppcmp.py <a> <b> [K0-K1]     a, b: wrf | tight | cont (Fortran replays) | var_out | <dir with iso_<K>.npy>
"""
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare as cp  # noqa: E402
import metrics as mt  # noqa: E402
import stepdata as sd  # noqa: E402
from replay_column import kpp_indices, KPP2CHEM  # noqa: E402  (stepdata put chem170_full on the path)
import wrfchem_paths as P  # noqa: E402

KIDX = {n: i - 1 for n, i in kpp_indices().items() if i <= 66}
SPEC = sorted(KIDX, key=KIDX.get)
KPPDIR = os.environ.get("KPPREF_DIR") or P.runs("kppref")   # kppref.py's output


def get(src, K):
    if src in ("wrf", "tight", "cont"):
        return np.load(f"{KPPDIR}/{src}_{K}.npy")
    if src in ("var_out", "var_in"):
        return np.asarray(sd.dump("cbmz_kpp", K)[src], float)
    f = Path(src) / f"iso_{K}.npy"
    return np.load(f) if f.exists() else None


def errors(a, b, steps):
    """{species: list of per-step dicts}: column abs and signed (a - b) in units of WRF's KPP step change
    Gk = sum |var_out - var_in| m / conv and of WRF's chemistry step change G (chem start -> end, for chem gases)."""
    out = {}
    mw = None
    for K in steps:
        A, B = get(a, K), get(b, K)
        if A is None or B is None:
            continue
        vi, vo = get("var_in", K), get("var_out", K)
        conv = sd.conv_of(K)
        m = cp.air_mass(K)
        ws = we = None
        for s, i in KIDX.items():
            x, y = A[i] / conv, B[i] / conv
            Gk = np.sum(np.abs(vo[i] - vi[i]) / conv * m)
            d = dict(K=K, abs_k=np.sum(np.abs(x - y) * m) / Gk, signed_k=np.sum((x - y) * m) / Gk,
                     rel=np.max(np.abs(x - y) / np.maximum(np.abs(y), 1e-3 * np.max(np.abs(y)) + 1e-300)),
                     l1_k=abs(x[0] - y[0]) / max(abs(vo[i, 0] - vi[i, 0]) / conv[0], 1e-300))
            if s in KPP2CHEM:
                if ws is None:
                    from msrun import case_mw
                    mw = case_mw(os.environ["KPPCMP_CASE"])   # any case of the comparison (molar masses)
                    ws, we = sd.wrf_state(K, "start", mw)["gas"], sd.wrf_state(K, "end", mw)["gas"]
                G = np.sum(np.abs(we[s] - ws[s]) * m)
                d["abs_g"] = np.sum(np.abs(x - y) * m) / G * 1.0
                d["signed_g"] = np.sum((x - y) * m) / G
            out.setdefault(s, []).append(d)
    return out


def table(E, sortkey="abs_k", top=None):
    rows = []
    for s, rs in E.items():
        def c(k):
            x = np.array([r[k] for r in rs if k in r], float)
            return x[np.isfinite(x)]
        rec = (s, len(rs))
        cells = []
        for k in ("abs_k", "signed_k", "l1_k", "abs_g", "signed_g"):
            x = c(k)
            cells.append((np.mean(x),) + tuple(mt.boot_ci(x, mt.BLOCK)) if len(x) else (np.nan,) * 3)
        rows.append((rec, cells, np.mean(c("rel"))))
    rows.sort(key=lambda r: -(r[1][0][0] if np.isfinite(r[1][0][0]) else -1))
    lines = ["gas | n | abs / KPP step change | signed / KPP step change | level 1 abs / its KPP change | "
             "abs / chemistry step change | signed / chemistry step change | mean max level rel err"]
    for (s, n), cells, rel in rows[:top]:
        f = lambda t, sg=True: f"{mt.f3(t[0], sg)} [{mt.f3(t[1], sg)}, {mt.f3(t[2], sg)}]" if np.isfinite(t[0]) else "-"
        lines.append(f"{s} | {n} | {f(cells[0], False)} | {f(cells[1])} | {f(cells[2], False)} | {f(cells[3], False)} | "
                     f"{f(cells[4])} | {rel:.2e}")
    return "\n".join(lines)


if __name__ == "__main__":
    a, b = sys.argv[1], sys.argv[2]
    steps = range(364, 414)
    if len(sys.argv) > 3:
        k0, k1 = map(int, sys.argv[3].split("-")); steps = range(k0, k1 + 1)
    print(table(errors(a, b, steps)))
