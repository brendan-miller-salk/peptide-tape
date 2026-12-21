"""calibrate: measure fragment mass error and derive the tolerances from data.

Every tolerance discriminate and ladder use can be read off this output rather
than assumed:

  * the SHAPE of the error (constant in ppm, as on an Orbitrap, or constant in
    Da, as in an ion trap), which decides between --ppm and --tol-da;
  * its CENTRE and SPREAD per group, which give the loose scoring tolerance and
    the verification window discriminate judges ions against;
  * how many MADs that window may span before chance matches dominate, from a
    shifted-ladder decoy control (every b/y ion moved by a mass no fragment
    has, then scored identically);
  * how often a random peptide of each length finds a near-cognate by chance,
    which sets the length floor for discriminate --reference.

The numbers baked into discriminate (TIGHT_MADS = 2, MIN_NEAR_COGNATE_LEN = 9)
were derived with this on one Orbitrap / ion-trap dataset. Run it on yours.
"""
from __future__ import annotations

import random
from collections import defaultdict

import numpy as np
import pandas as pd

from . import discriminate as dc
from . import ladder as ld

DECOY_SHIFT_DA = 11.5          # no b/y fragment differs from a real one by this
ERROR_WINDOW_DA = 0.6          # beyond this the nearest peak is unrelated
MAD_MULTIPLES = (1, 2, 3, 4, 5, 6)
FIXED_DA = (0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5)
FIXED_PPM = (10, 20, 50, 100, 400)
CHANCE_LENGTHS = (7, 8, 9, 10, 11, 12, 14, 16, 20)
MIN_IONS_PER_BIN = 8


def errors_with_mz(peptide, mods, nterm, cterm, charge, obs_mz, *, fixed=None,
                   window=ERROR_WINDOW_DA, shift=0.0):
    """(theoretical m/z, signed Da error) of the nearest peak to each singly
    charged b/y ion, for ions with a peak within +/-window. shift moves the
    whole ladder, which is how the decoy control is made."""
    mods = ld.apply_fixed_mods(peptide, mods or {}, fixed or {})
    t, o, z, mz = ld.theoretical_ladder(peptide, mods, nterm, cterm, int(charge))
    mz = np.asarray(mz, dtype=float)[np.asarray(z) == 1] + shift
    obs = np.sort(np.asarray(obs_mz, dtype=float))
    if not len(obs) or not len(mz):
        return np.array([]), np.array([])
    k = np.searchsorted(obs, mz)
    lo = obs[np.clip(k - 1, 0, len(obs) - 1)]
    hi = obs[np.clip(k, 0, len(obs) - 1)]
    near = np.where(np.abs(lo - mz) <= np.abs(hi - mz), lo, hi)
    d = near - mz
    keep = np.abs(d) <= window
    return mz[keep], d[keep]


def summarise(err, mz=None):
    """centre, MAD, quartiles and the sign balance of an error sample, in Da
    and, when m/z is given, in ppm."""
    e = np.asarray(err, dtype=float)
    if not len(e):
        return {"n_ions": 0}
    c = float(np.median(e))
    out = {"n_ions": int(len(e)), "centre_da": c,
           "mad_da": float(np.median(np.abs(e - c))),
           "q25_da": float(np.percentile(e, 25)), "q75_da": float(np.percentile(e, 75)),
           "positive_frac": float((e > 0).mean())}
    if mz is not None and len(mz) == len(e):
        ppm = e / np.asarray(mz, dtype=float) * 1e6
        cp = float(np.median(ppm))
        out.update(centre_ppm=cp, mad_ppm=float(np.median(np.abs(ppm - cp))))
    return out


def shape(mz, err, nbins=5, min_per_bin=MIN_IONS_PER_BIN):
    """Error by m/z bin, in Da and in ppm, and which of the two is flatter.

    An Orbitrap's error is constant in ppm, so its Da spread grows with m/z;
    an ion trap's is constant in Da, so its ppm spread shrinks with m/z. The
    flatter unit is the right one for a tolerance. Returns (rows, verdict)
    where verdict is "da", "ppm" or None when there are too few ions to say.
    """
    mz, err = np.asarray(mz, dtype=float), np.asarray(err, dtype=float)
    nbins = max(2, min(nbins, len(mz) // min_per_bin))
    if len(mz) < 2 * min_per_bin:
        return [], None
    edges = np.quantile(mz, np.linspace(0, 1, nbins + 1))
    rows = []
    for i in range(nbins):
        sel = (mz >= edges[i]) & (mz <= edges[i + 1] if i == nbins - 1 else mz < edges[i + 1])
        if sel.sum() < min_per_bin:
            continue
        da, ppm = err[sel], err[sel] / mz[sel] * 1e6
        rows.append({"mz_lo": float(edges[i]), "mz_hi": float(edges[i + 1]), "n_ions": int(sel.sum()),
                     "median_da": float(np.median(da)),
                     "mad_da": float(np.median(np.abs(da - np.median(da)))),
                     "median_ppm": float(np.median(ppm)),
                     "mad_ppm": float(np.median(np.abs(ppm - np.median(ppm))))})
    if len(rows) < 2:
        return rows, None
    spread = lambda k: max(r[k] for r in rows) / max(min(r[k] for r in rows), 1e-9)
    return rows, ("da" if spread("mad_da") <= spread("mad_ppm") else "ppm")


def sweep(real_mz, real, dec_mz, dec, centre, mad):
    """How many real and decoy ions each candidate window keeps.

    MAD multiples are centred on the measured error centre; fixed Da and ppm
    windows are centred on zero, which is how a search engine applies them.
    decoy/real is the contamination a window admits.
    """
    real, dec = np.asarray(real, dtype=float), np.asarray(dec, dtype=float)
    real_mz, dec_mz = np.asarray(real_mz, dtype=float), np.asarray(dec_mz, dtype=float)
    rows = []

    def row(kind, value, centre_at, half_real, half_dec):
        nr = int((np.abs(real - centre_at) <= half_real).sum())
        nd = int((np.abs(dec - centre_at) <= half_dec).sum())
        rows.append({"window": kind, "value": value, "real_kept": nr,
                     "real_frac": nr / len(real) if len(real) else np.nan,
                     "decoy_kept": nd,
                     "decoy_per_real": nd / nr if nr else np.nan})

    for k in MAD_MULTIPLES:
        h = max(k * mad, dc.TIGHT_MIN_DA)
        row("mad", k, centre, h, h)
    for d in FIXED_DA:
        row("da", d, 0.0, d, d)
    for p in FIXED_PPM:
        row("ppm", p, 0.0, real_mz * p / 1e6, dec_mz * p / 1e6)
    return rows


def recommend(key, summ, verdict, sweep_rows, mads):
    """One line a person can act on, per group."""
    if summ.get("n_ions", 0) < dc.TIGHT_MIN_IONS:
        return f"[{key}] too few matched ions to calibrate"
    c, m = summ["centre_da"], summ["mad_da"]
    half = max(mads * m, dc.TIGHT_MIN_DA)
    at = {(r["window"], r["value"]): r for r in sweep_rows}
    rec = at.get(("mad", mads), {})
    out = [f"[{key}] {summ['n_ions']} ions: centre {c:+.4f} Da, MAD {m:.4f} Da, "
           f"{100 * summ['positive_frac']:.0f}% positive"]
    if verdict == "da":
        loose = float(np.ceil((abs(c) + 3 * m) * 20) / 20)      # up to 0.05
        out.append(f"  error is flat in Da (ion trap shape): score with --tol-da-by {key}={loose:g}")
    elif verdict == "ppm":
        loose = float(np.ceil(3 * summ.get("mad_ppm", 5.0) / 5) * 5)       # up to 5 ppm
        out.append(f"  error is flat in ppm (Orbitrap shape): score with --ppm-by {key}={loose:g}")
    else:
        out.append("  too few ions across m/z to tell Da from ppm shape")
    if abs(c) > 3 * max(m, 1e-9):
        out.append(f"  systematic offset of {c:+.4f} Da: a window centred on zero rejects real ions")
    out.append(f"  verification window: {c:+.4f} +/- {half:.4f} Da ({mads:g} MAD)"
               + (f", admits {100 * rec['decoy_per_real']:.1f}% decoy, keeps "
                  f"{100 * rec['real_frac']:.0f}% of real ions" if rec else ""))
    return "\n".join(out)


def run(psms, spectra, *, fixed=None, by_col=None, decoy_shift=DECOY_SHIFT_DA,
        window=ERROR_WINDOW_DA, mads=dc.TIGHT_MADS, log=None):
    """Returns (summary, sweep, shape) DataFrames, one group per --ppm-by-col key."""
    src = ld.SpectrumSource(spectra)
    g = defaultdict(lambda: {"mz": [], "err": [], "dmz": [], "dec": []})
    scanned = 0
    for h in psms.itertuples(index=False):
        try:
            obs = src.get(str(h.file), int(h.scan))
        except Exception as e:
            if log:
                log(f"  {h.peptide}: {e}")
            continue
        key = getattr(h, by_col, None) if by_col else "all"
        mz, err = errors_with_mz(h.peptide, h.mods, h.nterm, h.cterm, h.charge, obs,
                                 fixed=fixed, window=window)
        dmz, dec = errors_with_mz(h.peptide, h.mods, h.nterm, h.cterm, h.charge, obs,
                                  fixed=fixed, window=window, shift=decoy_shift)
        g[key]["mz"] += mz.tolist(); g[key]["err"] += err.tolist()
        g[key]["dmz"] += dmz.tolist(); g[key]["dec"] += dec.tolist()
        scanned += 1
    if log:
        log(f"  {scanned} spectra scored")
    summ_rows, sweep_rows, shape_rows = [], [], []
    for key in sorted(g, key=str):
        d = g[key]
        s = summarise(d["err"], d["mz"])
        sh, verdict = shape(d["mz"], d["err"])
        s = {"group": key, **s, "shape": verdict or "", "n_decoy_ions": len(d["dec"])}
        if s["n_ions"] >= dc.TIGHT_MIN_IONS:
            sw = sweep(d["mz"], d["err"], d["dmz"], d["dec"], s["centre_da"], s["mad_da"])
            s["verify_half_da"] = max(mads * s["mad_da"], dc.TIGHT_MIN_DA)
            s["recommendation"] = recommend(key, s, verdict, sw, mads)
            sweep_rows += [{"group": key, **r} for r in sw]
        else:
            s["recommendation"] = recommend(key, s, verdict, [], mads)
        summ_rows.append(s)
        shape_rows += [{"group": key, **r} for r in sh]
        if log:
            log(s["recommendation"])
    return (pd.DataFrame(summ_rows), pd.DataFrame(sweep_rows), pd.DataFrame(shape_rows))


def chance_by_length(sequences, lengths=CHANCE_LENGTHS, n=40, max_subs=1, seed=0, log=None):
    """How often a random tryptic peptide of each length finds a <= max_subs
    neighbour in the reference. Sets the floor below which a near-cognate hit
    means nothing: on a 294k-sequence human reference, 70% at 7 aa, 15% at 8,
    0% at 9 and above."""
    rng = random.Random(seed)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    pool = [(L, "".join(rng.choice(aa) for _ in range(L - 1)) + rng.choice("KR"))
            for L in lengths for _ in range(n)]
    found = dc.nearest_in_reference_many([p for _, p in pool], sequences, max_subs,
                                         min_len=1, log=log)
    rows = []
    for L in lengths:
        peps = [p for l, p in pool if l == L]
        hit = sum(1 for p in peps if any(d <= max_subs for _, _, d in found.get(p, ())))
        rows.append({"length": L, "n_decoys": len(peps), "with_neighbour": hit,
                     "chance_frac": hit / len(peps)})
    return pd.DataFrame(rows)
