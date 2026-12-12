"""Free-run metrics for the multi-step runs, beyond the per-step error (used by stats.py and summary.py).

Every metric is a column error of ours against a reference (WRF-Chem's end-of-chemistry state, or another run),
weighted by layer air mass, in units of the reference's own gross change over a step,
G = sum over levels of |ref end - ref start| x air mass. "signed" is the column total's error, "abs" the summed
absolute per-level error (so errors of opposite sign at different levels do not cancel).

Quantities (mol/mol; gases from ppmv x 1e-6):
  NH3 HNO3 HCl H2SO4                gases
  SO4 NO3 Cl NH4 H2O_aer            particles, summed over the eight sections
  TNO3 = HNO3 + NO3, TNH = NH3 + NH4, TCl = HCl + Cl     gas-plus-particle totals: the partitioning between gas
                                    and particle (where WRF-Chem's own step-to-step oscillation lives) cancels out
  SO4x NO3x Clx NH4x H2O_aerx       particles summed over the sections OTHER than the oscillating small ones: sections
                                    SMALL_SECTIONS left out at levels SMALL_LEVELS, every section elsewhere

Multi-step averages: ours and the reference are averaged over consecutive non-overlapping windows of W steps (per
level) before the error is formed, and the error is divided by the window's mean G. An oscillation that alternates
from step to step averages out of both; a drift does not.

Intervals: 95% bootstrap intervals of the mean over steps use a moving-block bootstrap (blocks of BLOCK consecutive
steps, since successive steps are correlated); over windows, an ordinary bootstrap of the windows.
"""
import numpy as np

import compare as cp
import stepdata as sd

GASES = ["NH3", "HNO3", "HCl", "H2SO4"]
AER = {"SO4": 0, "NO3": 1, "Cl": 2, "NH4": 4}
SMALL_SECTIONS = (1, 2, 3, 4)      # 1-based
SMALL_LEVELS = range(8, 18)        # 1-based, levels 8-17
BLOCK = 5
NBOOT = 4000
VARS = ["NH3", "HNO3", "HCl", "H2SO4", "SO4", "NO3", "NH4", "Cl", "H2O_aer",
        "TNO3", "TNH", "TCl", "SO4x", "NO3x", "NH4x", "Clx", "H2O_aerx"]


def _keep_mask(nl, nb=8):
    k = np.ones((nl, nb))
    for L in SMALL_LEVELS:
        for s in SMALL_SECTIONS:
            k[L - 1, s - 1] = 0.0
    return k


def quantities(gas, r, water=None):
    """Per-level quantities (mol/mol) from gases (ppmv), r[lev, bin, comp] and the stored water[lev, bin]."""
    q = {g: np.asarray(gas[g]) * 1e-6 for g in GASES}
    keep = _keep_mask(r.shape[0], r.shape[1])
    for a, c in AER.items():
        q[a] = r[:, :, c].sum(1)
        q[a + "x"] = (r[:, :, c] * keep).sum(1)
    if water is not None:
        q["H2O_aer"] = water.sum(1)
        q["H2O_aerx"] = (water * keep).sum(1)
    q["TNO3"] = q["HNO3"] + q["NO3"]
    q["TNH"] = q["NH3"] + q["NH4"]
    q["TCl"] = q["HCl"] + q["Cl"]
    return q


def ours(outdir, K):
    from pathlib import Path
    f = Path(outdir) / f"end_{K}.npz"
    if not f.exists():
        return None
    z = np.load(f)
    gas = {g: z[f"gas_{g}"] for g in GASES}
    return quantities(gas, z["r"], z["water"] if "water" in z.files else None)


def wrf(K, where, mw):
    s = sd.wrf_state(K, where, mw)
    return quantities(s["gas"], s["r"], s["water"])


def series(outdir, mw, ref="wrf", steps=None):
    """{K: (ours, ref end, ref start (WRF's chemistry start), air mass)} for the steps both have."""
    out = {}
    ks = cp.steps_of(outdir)
    if steps is not None:
        ks = [k for k in ks if k in steps]
    for K in ks:
        o = ours(outdir, K)
        r = wrf(K, "end", mw) if ref == "wrf" else ours(ref, K)
        if o is None or r is None:
            continue
        out[K] = (o, r, wrf(K, "start", mw), cp.air_mass(K))
    return out


def step_errors(S, v):
    """Per step: (K, signed column error / G, summed |per-level error| / G)."""
    rows = []
    for K, (o, r, s, m) in sorted(S.items()):
        if v not in o or v not in r:
            continue
        G = np.sum(np.abs(r[v] - s[v]) * m)
        rows.append((K, np.sum((o[v] - r[v]) * m) / G, np.sum(np.abs(o[v] - r[v]) * m) / G))
    return np.array(rows)


def window_errors(S, v, W):
    """Per window of W consecutive steps: (first K, signed, abs) errors of the window-mean profiles / mean G."""
    ks = sorted(K for K, x in S.items() if v in x[0] and v in x[1])
    rows = []
    for i in range(0, len(ks) - W + 1, W):
        w = ks[i:i + W]
        if w[-1] - w[0] != W - 1:
            continue
        o = np.mean([S[K][0][v] for K in w], 0)
        r = np.mean([S[K][1][v] for K in w], 0)
        m = np.mean([S[K][3] for K in w], 0)
        G = np.mean([np.sum(np.abs(S[K][1][v] - S[K][2][v]) * S[K][3]) for K in w])
        rows.append((w[0], np.sum((o - r) * m) / G, np.sum(np.abs(o - r) * m) / G))
    return np.array(rows)


def level_errors(S, v, levs):
    """Time-mean over steps of the per-level relative error (ours - ref)/max(|ref|, 1e-3 max|ref|) at levels levs,
    with 95% moving-block bootstrap intervals: {L: (mean, lo, hi)}."""
    ks = sorted(K for K, x in S.items() if v in x[0] and v in x[1])
    E = []
    for K in ks:
        o, r = S[K][0][v], S[K][1][v]
        fl = 1e-3 * np.max(np.abs(r))
        E.append((o - r) / np.maximum(np.abs(r), fl))
    E = np.array(E)
    return {L: (E[:, L - 1].mean(),) + boot_ci(E[:, L - 1], BLOCK) for L in levs}


def boot_ci(x, block=1, nboot=NBOOT, seed=0):
    """95% bootstrap interval of the mean of x: moving blocks of length block (block = 1: ordinary)."""
    x = np.asarray(x, float)
    n = len(x)
    if n < 2:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    b = max(1, min(block, n))
    nblk = int(np.ceil(n / b))
    starts = rng.integers(0, n - b + 1, size=(nboot, nblk))
    idx = (starts[:, :, None] + np.arange(b)[None, None, :]).reshape(nboot, -1)[:, :n]
    means = x[idx].mean(1)
    return tuple(np.percentile(means, [2.5, 97.5]))


def f3(x, sign=True):
    """A number with three decimals, or three significant digits when it is smaller than 0.01."""
    if np.isfinite(x) and x != 0 and abs(x) < 0.01:
        return f"{x:+.2e}" if sign else f"{x:.2e}"
    return f"{x:+.3f}" if sign else f"{x:.3f}"


def fmt_ci(x, block):
    lo, hi = boot_ci(x, block)
    return f"{f3(np.mean(x))} [{f3(lo)}, {f3(hi)}]"
