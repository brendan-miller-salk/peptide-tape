"""Do a novel ORF's peptides lie on nucleotides that also encode an annotated CDS?

Peptide specificity asks whether a peptide's *sequence* occurs elsewhere. A
peptide can be unique by sequence and still be read from the same nucleotides
as an annotated CDS in another frame (e.g. the part of a uoORF that overlaps
the main ORF). This module answers the genomic question, in any frame.

1. Place each peptide on the genome: find it in the ORF's protein sequence and
   map amino acids [a, b) to CDS nucleotides [3a, 3b) along the ORF's spliced
   CDS blocks (from a GTF or BED12 of ORF models).
2. Merge the annotated CDS (from an annotation GTF) per chromosome and strand,
   leaving out records that belong to the ORFs themselves.
3. A peptide overlaps when >= min_overlap_nt of its nucleotides fall in that
   merged CDS on the same strand (or either strand with strand='both').

Generalizes the atlas's peptide_cds_overlap.py, which read a pre-built peptide
BED12 (still accepted via --peptide-bed) and a per-smORF CDS table.
"""
from __future__ import annotations

import bisect
import re
from collections import defaultdict

import pandas as pd

from .io import open_text

_ATTR = re.compile(r'(\S+)\s+"([^"]*)"')


def read_gtf_cds(path, *, feature="CDS", id_attr="transcript_id", exclude_sources=(),
                 attr_filter=None):
    """{id: (chrom, strand, [(start0, end), ...])} for CDS records, 0-based half-open.
    attr_filter: (key, regex) a record must match to be kept."""
    out = defaultdict(lambda: [None, None, []])
    rx = (attr_filter[0], re.compile(attr_filter[1])) if attr_filter else None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != feature or f[1] in exclude_sources:
                continue
            attrs = dict(_ATTR.findall(f[8]))
            if rx and not rx[1].search(attrs.get(rx[0], "")):
                continue
            key = attrs.get(id_attr)
            if key is None:
                continue
            rec = out[key]
            rec[0], rec[1] = f[0], f[6]
            rec[2].append((int(f[3]) - 1, int(f[4])))
    return {k: (c, s, sorted(b)) for k, (c, s, b) in out.items()}


def read_bed12_cds(path):
    """{name: (chrom, strand, [(start0, end), ...])}: blocks clipped to thickStart..thickEnd."""
    out = {}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            s, ts, te = int(f[1]), int(f[6]), int(f[7])
            sizes = [int(x) for x in f[10].rstrip(",").split(",")]
            starts = [int(x) for x in f[11].rstrip(",").split(",")]
            blocks = []
            for z, o in zip(sizes, starts):
                a, b = max(s + o, ts), min(s + o + z, te)
                if a < b:
                    blocks.append((a, b))
            out[f[3]] = (f[0], f[5], blocks)
    return out


def merge_intervals(recs, exclude_ids=()):
    """Merged CDS per (chrom, strand) as (starts, ends) lists for bisect."""
    by = defaultdict(list)
    ex = set(exclude_ids)
    for k, (c, s, blocks) in recs.items():
        if k in ex:
            continue
        by[(c, s)].extend(blocks)
    merged = {}
    for key, ivs in by.items():
        ivs.sort()
        m = [list(ivs[0])]
        for a, b in ivs[1:]:
            if a <= m[-1][1]:
                m[-1][1] = max(m[-1][1], b)
            else:
                m.append([a, b])
        merged[key] = ([a for a, _ in m], [b for _, b in m])
    return merged


def overlap_nt(blocks, merged_cs):
    if merged_cs is None:
        return 0
    starts, ends = merged_cs
    tot = 0
    for a, b in blocks:
        k = bisect.bisect_right(starts, b) - 1
        while k >= 0 and ends[k] > a:
            tot += max(0, min(b, ends[k]) - max(a, starts[k]))
            k -= 1
    return tot


def peptide_blocks(cds_blocks, strand, aa_start, aa_end):
    """Genomic blocks of amino acids [aa_start, aa_end) of a CDS (transcript order)."""
    order = cds_blocks if strand == "+" else list(reversed(cds_blocks))
    lo, hi = 3 * aa_start, 3 * aa_end
    out, pos = [], 0
    for a, b in order:
        n = b - a
        s, e = max(lo, pos), min(hi, pos + n)
        if s < e:
            out.append((a + s - pos, a + e - pos) if strand == "+" else (b - (e - pos), b - (s - pos)))
        pos += n
    return sorted(out)


def place_peptides(query, orfs, log=print):
    """One row per (protein, peptide, occurrence) with genomic blocks. Proteins
    with no usable ORF model keep their peptides with blocks=None, so they are
    reported as 'Not placed' rather than dropped."""
    rows, bad, missing = [], 0, 0
    for r in query.itertuples(index=False):
        if not r.peptides:
            continue
        orf = orfs.get(r.protein_id)
        ok = orf is not None
        if ok:
            chrom, strand, blocks = orf
            cds_nt = sum(b - a for a, b in blocks)
            ok = cds_nt in (3 * len(r.sequence), 3 * len(r.sequence) + 3)
            bad += not ok
        else:
            missing += 1
        if not ok:
            rows += [(r.protein_id, p, None, None, None, None, None) for p in r.peptides]
            continue
        for p in r.peptides:
            i = r.sequence.find(p)
            if i < 0:
                rows.append((r.protein_id, p, chrom, strand, None, None, None))
                continue
            while i >= 0:
                rows.append((r.protein_id, p, chrom, strand, i, i + len(p),
                             peptide_blocks(blocks, strand, i, i + len(p))))
                i = r.sequence.find(p, i + 1)
    if bad:
        log(f"  {bad} ORFs not placed: CDS length is not 3 x protein length (+3 for a stop)")
    if missing:
        log(f"  {missing} proteins not placed: no ORF model with that ID")
    return pd.DataFrame(rows, columns=["protein_id", "peptide", "chrom", "strand", "aa_start", "aa_end", "blocks"])


def read_peptide_bed(path, sep="|"):
    """Pre-placed peptides: BED12 with name '<protein_id><sep><PEPTIDE>' (atlas format)."""
    rows = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            s = int(f[1])
            blocks = [(s + int(o), s + int(o) + int(z)) for z, o in
                      zip(f[10].rstrip(",").split(","), f[11].rstrip(",").split(","))]
            pid, pep = f[3].split(sep, 1)
            rows.append((pid, pep, f[0], f[5], None, None, blocks))
    return pd.DataFrame(rows, columns=["protein_id", "peptide", "chrom", "strand", "aa_start", "aa_end", "blocks"])


def run(placed, merged, *, strand_mode="same", min_overlap_nt=1):
    """merged: {(chrom, strand): (starts, ends)} from merge_intervals, or
    {protein_id: (starts, ends)} with per_protein=True semantics when keys are
    not tuples (atlas regression: CDS precomputed per ORF, same strand)."""
    pep = placed.copy()
    flip = {"+": "-", "-": "+"}
    per_protein = bool(merged) and not isinstance(next(iter(merged)), tuple)

    def ov(r):
        if r.blocks is None:
            return None
        if per_protein:
            return overlap_nt(r.blocks, merged.get(r.protein_id))
        n = overlap_nt(r.blocks, merged.get((r.chrom, r.strand)))
        if strand_mode == "both":
            n += overlap_nt(r.blocks, merged.get((r.chrom, flip.get(r.strand))))
        return n

    pep["peptide_nt"] = pd.to_numeric(pd.Series(
        [sum(b - a for a, b in bl) if bl is not None else None for bl in pep.blocks], index=pep.index))
    pep["overlap_nt"] = pd.to_numeric(pd.Series([ov(r) for r in pep.itertuples(index=False)], index=pep.index))
    # a peptide found more than once in its protein: keep its most-overlapping placement
    pep = (pep.sort_values("overlap_nt", ascending=False, na_position="last")
              .drop_duplicates(["protein_id", "peptide"]).sort_index())
    placed_ok = pep.overlap_nt.notna()
    pep["overlaps"] = placed_ok & (pep.overlap_nt.fillna(0) >= min_overlap_nt)
    pep["frac"] = pep.overlap_nt / pep.peptide_nt
    pep["label"] = (pep.peptide + "(" + pep.overlap_nt.astype("Int64").astype(str) + "/"
                    + pep.peptide_nt.astype("Int64").astype(str) + " nt)").where(pep.overlaps)
    out = pep.groupby("protein_id", sort=True).agg(
        n_peptides=("peptide", "size"), n_placed=("overlap_nt", "count"),
        n_overlapping=("overlaps", "sum"), max_overlap_frac=("frac", "max"),
        overlapping_peptides=("label", lambda s: ";".join(s.dropna()))).reset_index()
    out["max_overlap_frac"] = out.max_overlap_frac.round(3)
    out["status"] = "No peptides"          # not "None": pandas reads that back as NaN
    out.loc[out.n_overlapping.gt(0), "status"] = "Some peptides"
    out.loc[out.n_overlapping.eq(out.n_placed) & out.n_placed.gt(0), "status"] = "All peptides"
    out.loc[out.n_placed.eq(0), "status"] = "Not placed"
    cols = ["protein_id", "status", "n_peptides", "n_placed", "n_overlapping", "max_overlap_frac",
            "overlapping_peptides"]
    return out[cols], pep.drop(columns=["label"])


def write_bed12(pep, path, track="peptides"):
    """Placed peptides as BED12 (name protein_id|PEPTIDE), loadable in a genome browser."""
    with open(path, "w") as fh:
        fh.write(f'track name="{track}" itemRgb="On"\n')
        for r in pep.itertuples(index=False):
            if r.blocks is None or not r.blocks:
                continue
            s, e = r.blocks[0][0], r.blocks[-1][1]
            fh.write("\t".join(map(str, [r.chrom, s, e, f"{r.protein_id}|{r.peptide}", 0, r.strand, s, e,
                                         "0,0,0", len(r.blocks),
                                         ",".join(str(b - a) for a, b in r.blocks) + ",",
                                         ",".join(str(a - s) for a, _ in r.blocks) + ","])) + "\n")
