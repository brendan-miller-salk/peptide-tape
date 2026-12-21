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

import pandas as pd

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
    """[(name, query_mz, twin_mz)] for ions whose mass differs by more than tol.

    Only ordinals the two share are compared. Unmodified residues on both
    sides, matching specificity._n_distinguishing, whose count this reproduces.
    """
    a, b = _singly(query), _singly(twin)
    return [(f"{k[0]}{k[1]}", v, b[k]) for k, v in
            sorted(a.items(), key=lambda x: (x[0][0], x[0][1]))
            if k in b and abs(v - b[k]) > tol]


def observed_ions(peptide, mods, nterm, cterm, charge, obs_mz, *, fixed=None, ppm=20.0):
    """{(ion_type, ordinal)} matched in this spectrum, singly charged.

    Takes the parsed form that ladder.normalize_psms already produces, so the
    modified sequence is not parsed twice.
    """
    mods = ld.apply_fixed_mods(peptide, mods or {}, fixed or {})
    t, o, z, mz = ld.theoretical_ladder(peptide, mods, nterm, cterm, int(charge))
    m = ld.match_ions(mz, obs_mz, ppm)
    return {(ti, int(oi)) for ti, oi, zi, ok in zip(t, o, z, m) if ok and zi == 1}


def run(spec, psms, spectra, *, ppm=20.0, ppm_by=None, by_col=None,
        fixed=None, tol=0.005, log=None):
    """One row per ambiguous (entry, peptide) pair.

    spec    specificity output (needs matched_entry_peptide, twin_peptide)
    psms    ladder.normalize_psms output (peptide, charge, file, scan, mods,
            nterm, cterm)
    ppm_by  optional {key: ppm} with by_col naming the PSM column holding key,
            for data where arms differ in mass accuracy (ion trap vs Orbitrap)
    """
    src = ld.SpectrumSource(spectra)
    amb = spec[spec["specificity"].astype(str).str.strip().ne("")
               & ~spec["specificity"].astype(str).str.startswith("Unique")]
    rows = []
    for r in amb.itertuples(index=False):
        queries = str(getattr(r, "matched_entry_peptide", "") or "").split(SEP)
        twins = str(getattr(r, "twin_peptide", "") or "").split(SEP)
        for q_raw, t_raw in zip(queries, twins):
            mq, mt = _CTX.match(q_raw.strip()), _CTX.match(t_raw.strip())
            if not (mq and mt):
                continue
            q, t = mq.group("body"), mt.group("body")
            disc = distinguishing_ions(q, t, tol)
            names = [d[0] for d in disc]
            seen, scanned = set(), 0
            for h in psms[psms["peptide"] == q].itertuples(index=False):
                try:
                    mz = src.get(str(h.file), int(h.scan))
                except Exception as e:          # missing run, missing scan
                    if log:
                        log(f"  {q}: {e}")
                    continue
                p = ppm if ppm_by is None else ppm_by.get(getattr(h, by_col, None), ppm)
                seen |= observed_ions(h.peptide, h.mods, h.nterm, h.cterm,
                                      h.charge, mz, fixed=fixed, ppm=p)
                scanned += 1
            got = [n for n in names if (n[0], int(n[1:])) in seen]
            # one ion is evidence, not proof: a single low-intensity peak inside
            # tolerance can be noise, so "all" and "some" are kept apart
            if not disc:
                v = "indistinguishable: no b/y ion differs"
            elif not scanned:
                v = "no spectrum scored"
            elif len(got) == len(disc):
                v = f"resolved: all {len(disc)} distinguishing ions observed"
            elif got:
                v = f"partly resolved: {len(got)}/{len(disc)} distinguishing ions observed"
            else:
                v = f"not resolved: 0/{len(disc)} distinguishing ions observed"
            rows.append({
                "protein_id": r.protein_id,
                "gene_name": getattr(r, "gene_name", ""),
                "specificity": r.specificity,
                "query_peptide": q,
                "twin_peptide": t,
                "twin_peptide_protein": getattr(r, "twin_peptide_protein", ""),
                "n_discriminating": len(disc),
                "discriminating_ions": ";".join(names),
                "n_observed_discriminating": len(got),
                "observed_discriminating_ions": ";".join(got),
                "n_spectra_scored": scanned,
                "discrimination_verdict": v,
            })
    cols = ["protein_id", "gene_name", "specificity", "query_peptide", "twin_peptide",
            "twin_peptide_protein", "n_discriminating", "discriminating_ions",
            "n_observed_discriminating", "observed_discriminating_ions",
            "n_spectra_scored", "discrimination_verdict"]
    return pd.DataFrame(rows, columns=cols)


DICTIONARY = [
    ("query_peptide", "The entry's peptide"),
    ("twin_peptide", "The matching stretch in the other protein"),
    ("n_discriminating", "b/y ions whose m/z differs between the two (0 = no spectrum can separate them)"),
    ("discriminating_ions", "Which ions those are, e.g. b6;y5"),
    ("n_observed_discriminating", "How many of them matched a peak in this entry's own spectra"),
    ("observed_discriminating_ions", "Which ones were observed"),
    ("n_spectra_scored", "PSMs found for this peptide and read from the spectrum files"),
    ("discrimination_verdict", "resolved (all seen) / partly resolved / not resolved / "
                               "indistinguishable (none differ) / no spectrum scored"),
]
