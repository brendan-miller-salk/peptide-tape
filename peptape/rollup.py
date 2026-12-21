"""Join the per-protein outputs into one table with one column per filter facet."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

KEEP = {
    "counts": None,   # all columns
    "ladder": None,
    "specificity": ["protein_id", "specificity", "verdict", "matching_genes", "enzyme_status"],
    "cds_overlap": ["protein_id", "status", "n_overlapping", "max_overlap_frac"],
}
RENAME = {"cds_overlap": {"status": "peptides_on_annotated_cds", "n_overlapping": "n_peptides_on_annotated_cds",
                          "max_overlap_frac": "max_peptide_frac_on_annotated_cds"}}


def run(tables: dict[str, Path]) -> pd.DataFrame:
    out = None
    for name, path in tables.items():
        if path is None:
            continue
        t = pd.read_csv(path, dtype={"protein_id": str})
        if KEEP.get(name):
            t = t[[c for c in KEEP[name] if c in t.columns]]
        t = t.rename(columns=RENAME.get(name, {}))
        out = t if out is None else out.merge(t, on="protein_id", how="outer")
    if out is None:
        raise ValueError("no tables given")
    return out
