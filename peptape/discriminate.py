"""Which b/y ions separate a peptide from its twin, and were they observed?

`specificity` reports how many fragment ions could tell a peptide from the
reference protein that might explain it (`n_fragment_ions_that_distinguish`),
and `ladder` reports how much of the b/y ladder a spectrum covers. Neither says
whether the ions that matter are among the ones seen, so an ambiguous
identification still has to be settled by opening the spectrum by hand.

This joins the two. For each ambiguous entry it recomputes both ladders, takes
the ions whose m/z differs, and intersects them with the ions matched in the
PSM's own spectrum:

    n_discriminating             ions that differ between query and twin
    discriminating_ions          which ones, e.g. "b6;y5"
    observed_discriminating_ions those that matched a peak
    discrimination_verdict       resolved / partly / not / indistinguishable

High ladder coverage does not imply resolution: a peptide can cover 92% of its
ladder and still be unresolved when the ion that differs is the one not seen,
and a letter-identical twin has no distinguishing ion at any coverage.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from collections import defaultdict

from . import ladder as ld

# specificity writes peptides as prev.PEPTIDE.next (see specificity._ctx)
_CTX = re.compile(r"^(?:.)\.(?P<body>[A-Z]+)\.(?:.)$")
SEP = " | "


def _singly(seq, mods=None, nterm=0.0, cterm=0.0):
    """Singly-charged b/y ladder as {(ion_type, ordinal): m/z}."""
    t, o, z, mz = ld.theoretical_ladder(seq, mods or {}, nterm, cterm,
                                        precursor_charge=2, max_frag_charge=1)
    return {(ti, int(oi)): m for ti, oi, zi, m in zip(t, o, z, mz) if zi == 1}


def distinguishing_ions(query, twin, tol=0.005):
    """[(name, query_mz, twin_mz)] for query ions no twin ion can explain.

    A query ion distinguishes when no twin ion of the same type (b or y) lies
    within tol of it, at any ordinal. Comparing ordinal to ordinal overcounts
    when the twin is a different length: in GGGAAHR vs GGQAHR (GG = Q) query
    b4 GGGA differs from twin b4 but is exactly twin b3 GGQ, so a peak there
    says nothing. Unmodified residues on both sides, the same rule as
    specificity._n_distinguishing, whose count this reproduces.

    twin_mz is the twin's ion at the same ordinal when that ion is itself
    distinguishing (no query ion of its type within tol), else None: a peak at
    a mass both ladders share is evidence for neither, so it is not weighed.
    """
    a, b = _singly(query), _singly(twin)

    def lone(mz, ion_type, other):
        return all(abs(mz - v) > tol for (t, _), v in other.items() if t == ion_type)

    out = []
    for k, v in sorted(a.items(), key=lambda x: (x[0][0], x[0][1])):
        if not lone(v, k[0], b):
            continue
        tw = b.get(k)
        out.append((f"{k[0]}{k[1]}", v,
                    tw if tw is not None and lone(tw, k[0], a) else None))
    return out


def observed_ions(peptide, mods, nterm, cterm, charge, obs_mz, *, fixed=None,
                  ppm=20.0, tol_da=None):
    """{(ion_type, ordinal)} matched in this spectrum, singly charged.

    Takes the parsed form that ladder.normalize_psms already produces, so the
    modified sequence is not parsed twice.
    """
    mods = ld.apply_fixed_mods(peptide, mods or {}, fixed or {})
    t, o, z, mz = ld.theoretical_ladder(peptide, mods, nterm, cterm, int(charge))
    m = ld.match_ions(mz, obs_mz, ppm, None, tol_da)
    return {(ti, int(oi)) for ti, oi, zi, ok in zip(t, o, z, m) if ok and zi == 1}


# Below this length a 1-substitution neighbour is the rule, not evidence.
# Measured with `peptape calibrate --reference` against a 294k-sequence human
# reference, 40 random tryptic decoys per length: 7 aa finds one 62.5% of the
# time, 8 aa 10%, 9 aa 2.5%, 10 aa and above 0%. So a short hit says nothing
# about the peptide and reporting it would only manufacture doubt. Re-derive
# this for your reference; it is a property of its size.
MIN_NEAR_COGNATE_LEN = 9

# A loose absolute tolerance is needed for ion trap data, but it also sweeps up
# unrelated peaks: against an 890-peak CID spectrum the random-match rate is
# 2.0% at 20 ppm and 40.5% at +/-0.3 Da. Ions seen only in the loose window are
# therefore weak evidence, and a run of them can imitate a real ion series.
#
# The test is NOT a fixed tight window. Ion trap error carries a systematic
# offset (one dataset: +0.115 Da, 87% of errors positive), so a tight window
# centred on zero rejects real ions wholesale -- at +/-0.05 Da it keeps only
# 42% of them -- and tests calibration rather than reality. Instead the offset
# and spread are MEASURED per group from the ions actually matched, and an ion
# counts when it sits within TIGHT_MADS of that centre.
#
# The centre and MAD are pooled over every scored spectrum in a group (the
# --ppm-by-col key, e.g. the arm), because calibration is a property of the
# instrument, not of one scan. Estimating them per spectrum is too noisy: with
# 6 matched ions the centre wobbles by +/-0.042 Da and the window keeps only
# 65% of real ions, against 80% at 40 ions.
#
# TIGHT_MADS = 2 comes from `peptape calibrate`'s shifted-ladder decoy control
# on that dataset (every b/y ion moved 11.5 Da, a mass no fragment has), which
# is where decoy contamination is still low before it climbs steeply:
#   HCD  2 MAD = +/-0.0063 Da  72% of real ions, 0.6% decoy
#   CID  2 MAD = +/-0.1265 Da  78% of real ions, 4.8% decoy
#        (1..6 MAD: 3.3, 4.8, 8.8, 13.7, 22.5, 35.4% decoy)
# Run calibrate on your own data; these are properties of one instrument pair.
TIGHT_MADS = 2.0
# Floor, so a handful of ions agreeing by luck cannot collapse the window.
TIGHT_MIN_DA = 0.005
# Below this many matched ions the offset and MAD are not estimable; fall back
# to the group's own tolerance and report nothing as loose-only.
TIGHT_MIN_IONS = 4

def ion_errors(peptide, mods, nterm, cterm, charge, obs_mz, *, fixed=None, window=0.6):
    """Signed Da error of the nearest peak to each singly-charged b/y ion.

    Only differences within +/-window are returned: beyond that the nearest
    peak is unrelated and says nothing about calibration.
    """
    mods = ld.apply_fixed_mods(peptide, mods or {}, fixed or {})
    t, o, z, mz = ld.theoretical_ladder(peptide, mods, nterm, cterm, int(charge))
    mz = np.asarray(mz, dtype=float)[np.asarray(z) == 1]
    obs = np.sort(np.asarray(obs_mz, dtype=float))
    if not len(obs) or not len(mz):
        return np.array([])
    k = np.searchsorted(obs, mz)
    lo = obs[np.clip(k - 1, 0, len(obs) - 1)]
    hi = obs[np.clip(k, 0, len(obs) - 1)]
    near = np.where(np.abs(lo - mz) <= np.abs(hi - mz), lo, hi)
    d = near - mz
    return d[np.abs(d) <= window]


def tight_window(errors, mads=TIGHT_MADS, min_da=TIGHT_MIN_DA, min_ions=TIGHT_MIN_IONS):
    """(centre, half-width) of the window real ions occupy, measured.

    Ion trap error is offset from zero, so the centre is the median rather
    than 0, and the width comes from the MAD of the ions themselves. Returns
    None when too few ions make the estimate meaningless.
    """
    e = np.asarray(errors, dtype=float)
    if len(e) < min_ions:
        return None
    centre = float(np.median(e))
    mad = float(np.median(np.abs(e - centre)))
    return centre, max(mads * mad, min_da)


def nearest_in_reference_many(peptides, sequences, max_subs=1, exclude=None, log=None,
                              min_len=MIN_NEAR_COGNATE_LEN):
    """nearest_in_reference for many peptides, scanning the reference once.

    Peptides shorter than min_len are skipped: see MIN_NEAR_COGNATE_LEN.

    One pass over the reference with every peptide of a given length compared
    at once; searching each peptide separately re-reads 300k sequences per
    peptide and is an order of magnitude slower.

    Returns {peptide: [(accession, stretch, n_substitutions), ...]}, best first.
    """
    queries = {q for q in peptides if len(q) >= min_len}
    skipped = len(set(peptides)) - len(queries)
    if log and skipped:
        log(f"    skipping {skipped} peptide(s) under {min_len} aa: a 1-substitution "
            f"neighbour is near-certain by chance at that length")
    by_len = defaultdict(list)
    for q in queries:
        by_len[len(q)].append(q)
    packs = {n: (qs, np.array([list(q.replace("I", "L").encode()) for q in qs],
                              dtype=np.uint8))
             for n, qs in by_len.items()}
    # Prefilter: with <= max_subs substitutions, a peptide split into
    # max_subs+1 equal chunks must match at least one chunk exactly (pigeonhole),
    # so only sequences containing some chunk can hold a hit. Checking that with
    # str.find skips almost the whole reference cheaply.
    seeds = defaultdict(set)
    for q in queries:
        qil = q.replace("I", "L")
        k = max_subs + 1
        step = max(1, len(qil) // k)
        for c in range(k):
            chunk = qil[c * step:(c + 1) * step if c < k - 1 else len(qil)]
            if chunk:
                seeds[chunk].add(q)
    hits = {q: [] for q in queries}
    for j, (acc, seq) in enumerate(sequences.items()):
        if log and j and j % 100000 == 0:
            log(f"    scanned {j:,} sequences")
        if acc == exclude:
            continue
        s_il = seq.replace("I", "L")
        cand = {q for chunk, qs in seeds.items() if chunk in s_il for q in qs}
        if not cand:
            continue
        a = np.frombuffer(s_il.encode(), dtype=np.uint8)
        for n, (qs, mat) in packs.items():
            keep = [i for i, q in enumerate(qs) if q in cand]
            if not keep or len(a) < n:
                continue
            sub = mat[keep]
            w = np.lib.stride_tricks.sliding_window_view(a, n)
            d = (w[:, None, :] != sub[None, :, :]).sum(axis=2)
            wi, qi = np.nonzero(d <= max_subs)
            for i, k in zip(wi, qi):
                hits[qs[keep[k]]].append((acc, seq[i:i + n], int(d[i, k])))
    return {q: sorted(v, key=lambda x: x[2]) for q, v in hits.items()}


def nearest_in_reference(peptide, sequences, max_subs=1, exclude=None):
    """Same-length stretches in the reference differing by <= max_subs residues.

    specificity only searches exact-composition variants (I/L, same-mass swaps,
    deamidation), so a plain substitution never shows up there and the entry is
    called Unique. A near-cognate of an abundant protein is exactly that case:
    ACTBP11's HQGVMVSMGQK differs from beta-actin by one S->G, which is 30 Da
    and so invisible to a same-mass search.

    Returns [(accession, matched_stretch, n_substitutions)], best first.
    Brute force over the reference, so pass the peptides you care about.
    """
    n = len(peptide)
    pep = np.frombuffer(peptide.replace("I", "L").encode(), dtype="S1")
    out = []
    for acc, seq in sequences.items():
        if acc == exclude or len(seq) < n:
            continue
        a = np.frombuffer(seq.replace("I", "L").encode(), dtype="S1")
        # sliding windows without copying, then substitutions per window
        w = np.lib.stride_tricks.sliding_window_view(a, n)
        d = (w != pep).sum(axis=1)
        for i in np.flatnonzero(d <= max_subs):
            out.append((acc, seq[i:i + n], int(d[i])))
    return sorted(out, key=lambda x: x[2])


def run(spec, psms, spectra, *, ppm=20.0, ppm_by=None, by_col=None,
        tol_da=None, tol_da_by=None, fixed=None, tol=0.005,
        include_unique=False, near_twins=None, tight_mads=TIGHT_MADS, log=None):
    """One row per ambiguous (entry, peptide) pair.

    spec    specificity output (needs matched_entry_peptide, twin_peptide)
    psms    ladder.normalize_psms output (peptide, charge, file, scan, mods,
            nterm, cterm)
    ppm_by  optional {key: ppm} with by_col naming the PSM column holding key,
            for data where arms differ in mass accuracy (ion trap vs Orbitrap)
    tol_da,
    tol_da_by
            the same in absolute Da, which is the right shape for ion trap
            data; when given for a key it takes precedence over ppm
    """
    src = ld.SpectrumSource(spectra)
    sel = spec["specificity"].astype(str).str.strip().ne("")
    if not include_unique:
        sel &= ~spec["specificity"].astype(str).str.startswith("Unique")
    amb = spec[sel]
    # Pool the fragment error over every spectrum of a group first, so the
    # tight window reflects the instrument rather than one short peptide.
    pooled = defaultdict(list)
    for h in psms.itertuples(index=False):
        try:
            mz = src.get(str(h.file), int(h.scan))
        except Exception:
            continue
        k = getattr(h, by_col, None) if by_col else None
        pooled[k].extend(ion_errors(h.peptide, h.mods, h.nterm, h.cterm,
                                    h.charge, mz, fixed=fixed).tolist())
    windows = {k: tight_window(v, mads=tight_mads) for k, v in pooled.items()}
    if log:
        for k, w in sorted(windows.items(), key=lambda x: str(x[0])):
            k = "all" if k is None else k
            if w:
                log(f"  tight window [{k}]: {w[0]:+.4f} +/- {w[1]:.4f} Da "
                    f"from {len(pooled[k])} matched ions")
            else:
                log(f"  tight window [{k}]: too few ions; falling back to the "
                    f"group tolerance")
    rows = []
    for r in amb.itertuples(index=False):
        queries = str(getattr(r, "matched_entry_peptide", "") or "").split(SEP)
        twins = str(getattr(r, "twin_peptide", "") or "").split(SEP)
        pairs = [(a, b, "") for a, b in zip(queries, twins)]
        if near_twins is not None:
            # near_twins carries bare sequences; give them the X.PEP.X shape
            # the specificity-derived pairs already have so _CTX accepts both.
            pairs += [(f"-.{a}.-", f"-.{b}.-", lab)
                      for a, b, lab in near_twins.get(r.protein_id, [])]
        for q_raw, t_raw, label in pairs:
            mq, mt = _CTX.match(q_raw.strip()), _CTX.match(t_raw.strip())
            if not (mq and mt):
                continue
            q, t = mq.group("body"), mt.group("body")
            # a letter-identical twin is a real finding (nothing can separate
            # them), so it is kept; only a near-cognate search returning the
            # peptide's own sequence is dropped, via exclude= at the call site
            disc = distinguishing_ions(q, t, tol)
            names = [d[0] for d in disc]
            seen, tight_seen, scanned = set(), set(), 0
            ion_err, used_windows = {}, {}      # per ion: (error, centre it was judged against)
            for h in psms[psms["peptide"] == q].itertuples(index=False):
                try:
                    mz = src.get(str(h.file), int(h.scan))
                except Exception as e:          # missing run, missing scan
                    if log:
                        log(f"  {q}: {e}")
                    continue
                key = getattr(h, by_col, None) if by_col else None
                p = ppm if ppm_by is None else ppm_by.get(key, ppm)
                da = tol_da if tol_da_by is None else tol_da_by.get(key, tol_da)
                seen |= observed_ions(h.peptide, h.mods, h.nterm, h.cterm,
                                      h.charge, mz, fixed=fixed, ppm=p, tol_da=da)
                # Score again inside the window real ions actually occupy in
                # THIS spectrum, measured rather than assumed: ion trap error
                # is offset from zero, so a tight window centred on 0 would
                # reject real ions and test calibration instead of reality.
                win = windows.get(key)
                ref = win[0] if win else 0.0
                for n_, e_ in ld.named_ion_errors(h.peptide, h.mods, h.nterm, h.cterm,
                                               h.charge, mz, fixed=fixed).items():
                    # keep, per ion, the spectrum where it sat closest to centre
                    if n_ not in ion_err or abs(e_ - ref) < abs(ion_err[n_][0] - ion_err[n_][1]):
                        ion_err[n_] = (e_, ref)
                if win:
                    used_windows[key] = win
                if win is None:              # too few ions to estimate; do not
                    tight_seen |= observed_ions(   # invent a verdict from noise
                        h.peptide, h.mods, h.nterm, h.cterm, h.charge, mz,
                        fixed=fixed, ppm=p, tol_da=da)
                else:
                    centre, half = win
                    tight_seen |= observed_ions(
                        h.peptide, h.mods, h.nterm, h.cterm, h.charge,
                        np.asarray(mz, dtype=float) - centre,
                        fixed=fixed, ppm=p, tol_da=half)
                scanned += 1
            got = [n for n in names if (n[0], int(n[1:])) in seen]
            tight = [n for n in got if (n[0], int(n[1:])) in tight_seen]
            loose_only = [n for n in got if n not in tight]
            got_err = [f"{n}:{ion_err[n][0]:+.3f}" for n in got if n in ion_err]
            te = np.array([ion_err[n][0] for n in tight if n in ion_err])
            ion_mad = float(np.median(np.abs(te - np.median(te)))) if len(te) >= 3 else np.nan
            wins = "|".join(f"{'all' if k is None else k}:{c:+.4f}+/-{hh:.4f}"
                            for k, (c, hh) in sorted(used_windows.items(), key=lambda x: str(x[0])))
            # one ion is evidence, not proof: a single low-intensity peak inside
            # tolerance can be noise, so "all" and "some" are kept apart
            if not disc:
                v = "indistinguishable: no b/y ion differs"
            elif not scanned:
                v = "no spectrum scored"
            elif not tight:
                # every hit vanished on tightening: that is a tolerance
                # artefact, not evidence, so it does not count as resolution
                v = (f"not resolved: 0/{len(disc)} at tight tolerance"
                     + (f" ({len(got)} seen only at the loose tolerance)" if got else ""))
            elif len(tight) == len(disc):
                v = f"resolved: all {len(disc)} distinguishing ions observed"
            else:
                v = (f"partly resolved: {len(tight)}/{len(disc)} distinguishing ions observed"
                     + (f", +{len(loose_only)} loose-only" if loose_only else ""))
            rows.append({
                "protein_id": r.protein_id,
                "gene_name": getattr(r, "gene_name", ""),
                "specificity": r.specificity,
                "query_peptide": q,
                "twin_peptide": t,
                "twin_peptide_protein": label or getattr(r, "twin_peptide_protein", ""),
                "n_discriminating": len(disc),
                "discriminating_ions": ";".join(names),
                "n_observed_discriminating": len(got),
                "observed_discriminating_ions": ";".join(got),
                "n_observed_tight": len(tight),
                "observed_loose_only_ions": ";".join(loose_only),
                "discriminating_ion_errors": ";".join(got_err),
                "discriminating_ion_mad": ion_mad,
                "verify_windows": wins,
                "n_spectra_scored": scanned,
                "discrimination_verdict": v,
            })
    cols = ["protein_id", "gene_name", "specificity", "query_peptide", "twin_peptide",
            "twin_peptide_protein", "n_discriminating", "discriminating_ions",
            "n_observed_discriminating", "observed_discriminating_ions",
            "n_observed_tight", "observed_loose_only_ions",
            "discriminating_ion_errors", "discriminating_ion_mad", "verify_windows",
            "n_spectra_scored", "discrimination_verdict"]
    return pd.DataFrame(rows, columns=cols)


DICTIONARY = [
    ("query_peptide", "The entry's peptide"),
    ("twin_peptide", "The matching stretch in the other protein"),
    ("n_discriminating", "b/y ions whose m/z differs between the two (0 = no spectrum can separate them)"),
    ("discriminating_ions", "Which ions those are, e.g. b6;y5"),
    ("n_observed_discriminating", "How many of them matched a peak in this entry's own spectra"),
    ("observed_discriminating_ions", "Which ones were observed"),
    ("n_observed_tight", f"How many sit within {TIGHT_MADS} MAD of the error centre measured for that group. Only these count toward the verdict"),
    ("observed_loose_only_ions", "Seen at the run's tolerance but outside the measured window: likely unrelated peaks, not evidence"),
    ("discriminating_ion_errors", "Signed Da error of each observed distinguishing ion, e.g. b4:+0.020;b5:+0.111. Read these for consistency"),
    ("discriminating_ion_mad", "MAD of the verified ions' errors (3+ ions). Tight = one real series; wide = scattered chance matches"),
    ("verify_windows", "The measured window each group's ions were judged against, centre +/- half-width in Da"),
    ("n_spectra_scored", "PSMs found for this peptide and read from the spectrum files"),
    ("discrimination_verdict", "resolved (all seen) / partly resolved / not resolved / "
                               "indistinguishable (none differ) / no spectrum scored"),
]
