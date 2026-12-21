"""Regression: does peptape reproduce the Brain Microprotein Atlas outputs?

Needs a checkout of the atlas repo (github.com/brendan-miller-salk/brain-microprotein-atlas)
with its GTF_and_BED_files/ (Zenodo `large_data_tables` archive).

    python tests/reproduce_atlas.py --atlas ../Github cds
    python tests/reproduce_atlas.py --atlas ../Github specificity --uniprot up5640_iso.fasta.gz --processes 8

cds          peptides on annotated CDS, two ways:
             (a) atlas inputs (pre-placed peptide BED + per-smORF CDS table): must match exactly
             (b) generic path (ORF GTF + annotation GTF, peptides placed by peptape):
                 checks the placement against the atlas BED and the verdict against (a)
specificity  peptide specificity with --legacy against unreviewed_microproteins_peptide_flags.csv.
             Exact agreement needs the same UniProt release the atlas used (not recorded;
             169,651 sequences incl. isoforms); expect a small number of differences otherwise.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from peptape import cds_overlap as co, specificity as sp  # noqa: E402
from peptape.io import load_query  # noqa: E402


def master_query(atlas, databases):
    m = load_query(atlas / "Code/data/microprotein_master.zip", protein_col="gene_id",
                   peptide_col="peptide_sequence", gene_col="gene_name",
                   filter_expr=f"Database in {list(databases)}")
    return m


def report(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    return ok


def check_cds(atlas):
    shipped = pd.read_csv(atlas / "Code/data/peptide_cds_overlap.csv")
    bed = co.read_peptide_bed(atlas / "Code/data/browser_tracks/smorf_psm_genomic.bed")
    st = pd.read_csv(atlas / "Code/data/smorf_flank_structure.csv", usecols=["gene_id", "annotated_cds"])
    per = {}
    for g, s in zip(st.gene_id, st.annotated_cds):
        cs = sorted(tuple(map(int, b.split("-"))) for b in s.split(";")) if isinstance(s, str) and s else []
        per[g] = ([x for x, _ in cs], [y for _, y in cs])
    salk = bed[bed.protein_id.str.contains(r":\d+-\d+_F:", regex=True) & bed.protein_id.isin(per)]
    a, pep_a = co.run(salk, per)
    j = shipped.merge(a, left_on="gene_id", right_on="protein_id", suffixes=("_atlas", "_new"))
    same = (j.status_atlas == j.status_new) & (j.n_overlapping_atlas == j.n_overlapping_new)
    ok = report("cds (a) atlas inputs", same.all() and len(j) == len(shipped),
                f"{same.sum()}/{len(shipped)} smORFs identical")

    # (b) generic: place peptides from the ORF GTF, overlap with the annotation GTF
    q = master_query(atlas, ["Salk"])
    pep_in_bed = salk.groupby("protein_id").peptide.apply(set).to_dict()
    q = q[q.protein_id.isin(pep_in_bed)].copy()
    q["peptides"] = [[p for p in ps if p in pep_in_bed[g]] for g, ps in zip(q.protein_id, q.peptides)]
    orfs = co.read_gtf_cds(atlas / "GTF_and_BED_files/Unreviewed_Brain_Microproteins_Absent_from_UniProt.gtf")
    placed = co.place_peptides(q, orfs)
    placed = placed.drop_duplicates(["protein_id", "peptide"])
    cmp = placed.merge(salk[["protein_id", "peptide", "blocks"]], on=["protein_id", "peptide"],
                       suffixes=("_new", "_atlas"))
    same_blocks = [a == b for a, b in zip(cmp.blocks_new, cmp.blocks_atlas)]
    ok &= report("cds (b) peptide placement vs atlas BED", all(same_blocks),
                 f"{sum(same_blocks)}/{len(cmp)} peptides placed identically "
                 f"({len(salk)} in BED, {len(placed)} placed)")
    recs = co.read_gtf_cds(atlas / "GTF_and_BED_files/Ensembl_and_Unreviewed_Brain_Microproteins.gtf",
                           exclude_sources={"GTF2FastaPatched", "AltInitiation"})
    merged = co.merge_intervals(recs, exclude_ids=set(q.protein_id))
    b, _ = co.run(placed, merged)
    jb = a.merge(b, on="protein_id", suffixes=("_a", "_b"))
    same_b = jb.status_a == jb.status_b
    ok &= report("cds (b) verdict vs (a)", same_b.all(), f"{same_b.sum()}/{len(jb)} smORFs identical")
    if not same_b.all():
        print(jb.loc[~same_b, ["protein_id", "status_a", "status_b"]].head(10).to_string(index=False))
    return ok


def check_specificity(atlas, uniprot, processes):
    shipped = pd.read_csv(atlas / "Code/data/unreviewed_microproteins_peptide_flags.csv")
    q = master_query(atlas, ["Salk", "TrEMBL"])
    s = sp.Settings(met_clip=False, gene_cap=8)
    new = sp.run(q, [str(uniprot)], s, processes=processes)
    j = shipped.merge(new, left_on="gene_id", right_on="protein_id", suffixes=("_atlas", "_new"))
    same = j.interpretation_atlas == j.interpretation_new
    report("specificity --legacy vs shipped flags (exact; needs the atlas's UniProt release)", same.all(),
           f"{same.sum()}/{len(j)} entries identical ({len(shipped)} shipped)")
    # A newer, larger UniProt can only add matches: nothing the atlas called
    # ambiguous may come back unique, and nothing may gain or lose MS evidence.
    sup = "Supported: peptides unique to this entry"
    lost = (j.interpretation_atlas != sup) & (j.interpretation_new == sup)
    noms = (j.interpretation_atlas == "No MS evidence") != (j.interpretation_new == "No MS evidence")
    ok = report("specificity direction (no ambiguous -> unique, MS evidence unchanged)",
                not lost.any() and not noms.any(),
                f"{lost.sum()} ambiguous->unique, {noms.sum()} MS-evidence flips")
    if not same.all():
        d = j.loc[~same, ["gene_id", "interpretation_atlas", "interpretation_new"]]
        print(pd.crosstab(d.interpretation_atlas, d.interpretation_new).to_string())
        out = Path("specificity_differences.csv")
        d.to_csv(out, index=False)
        print(f"differences written to {out}")
    tw = j.loc[same & j.twin_peptide_atlas.notna(), ["twin_peptide_atlas", "twin_peptide_new"]].fillna("")
    same_tw = (tw.twin_peptide_atlas == tw.twin_peptide_new)
    report("specificity twin peptides (where verdicts agree)", same_tw.all(),
           f"{same_tw.sum()}/{len(tw)} identical")
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--atlas", type=Path, required=True, help="atlas repo root")
    sub = ap.add_subparsers(dest="what", required=True)
    sub.add_parser("cds")
    s = sub.add_parser("specificity")
    s.add_argument("--uniprot", type=Path, required=True)
    s.add_argument("--processes", type=int, default=8)
    a = ap.parse_args()
    ok = check_cds(a.atlas) if a.what == "cds" else check_specificity(a.atlas, a.uniprot, a.processes)
    sys.exit(0 if ok else 1)
