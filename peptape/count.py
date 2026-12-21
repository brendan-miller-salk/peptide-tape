"""Peptide evidence: how many distinct peptides support each protein.

n_peptides counts distinct sequences, as the atlas dashboard does: missed-
cleavage variants, Met+/- forms and nested peptides each count. n_sites
collapses those to non-overlapping locations, a stricter count. Any PSM- or
FDR-level gate belongs upstream (or in the loader's --filter on a long table).
"""
from __future__ import annotations

import pandas as pd

from .specificity import n_sites


def run(query: pd.DataFrame, tiers=(2, 3, 4)) -> pd.DataFrame:
    out = pd.DataFrame({
        "protein_id": query.protein_id,
        "n_peptides": query.peptides.map(lambda p: len(set(p))),
        "n_sites": query.peptides.map(n_sites),
    })
    for t in tiers:
        out[f"ge{t}_peptides"] = out.n_peptides >= t
        out[f"ge{t}_sites"] = out.n_sites >= t
    return out
