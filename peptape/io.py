"""Shared readers: FASTA, query-protein tables, peptide lists.

Every module takes the same normalized query table:

    protein_id   unique ID of the protein being evaluated (novel ORF, smORF, ...)
    sequence     its amino-acid sequence
    gene_name    optional; used only to call a match "same gene"
    peptides     list[str] of detected peptide sequences (unmodified, upper case)

`load_query` builds it from either a wide table (one row per protein, peptides
in one cell) or a long table (one row per protein-peptide pair).
"""
from __future__ import annotations

import ast
import gzip
import re
import zipfile
from pathlib import Path

import pandas as pd

_STRIP = re.compile(r"[^A-Z]")


def open_text(path):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def read_table(path, **kw) -> pd.DataFrame:
    """CSV/TSV, optionally gzipped or the only CSV inside a .zip."""
    path = str(path)
    if path.endswith(".zip"):
        zf = zipfile.ZipFile(path)
        inner = [n for n in zf.namelist() if n.endswith((".csv", ".tsv"))]
        if len(inner) != 1:
            raise ValueError(f"{path}: expected one CSV/TSV inside, found {inner}")
        sep = "\t" if inner[0].endswith(".tsv") else ","
        return pd.read_csv(zf.open(inner[0]), sep=sep, low_memory=False, **kw)
    sep = "\t" if re.search(r"\.(tsv|txt)(\.gz)?$", path) else ","
    return pd.read_csv(path, sep=sep, low_memory=False, **kw)


def read_fasta(path, gene_regex=r"GN=(\S+)"):
    """Yield (accession, gene_or_accession, sequence). UniProt-style headers
    (sp|P12345|NAME_HUMAN ... GN=XYZ) give the middle field as accession; any
    other header gives its first word."""
    gn = re.compile(gene_regex) if gene_regex else None
    acc = gene = None
    buf: list[str] = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if acc is not None:
                    yield acc, gene, "".join(buf)
                first = line[1:].split()[0]
                acc = first.split("|")[1] if first.count("|") >= 2 else first
                m = gn.search(line) if gn else None
                gene = m.group(1) if m else acc
                buf = []
            else:
                buf.append(line.strip())
        if acc is not None:
            yield acc, gene, "".join(buf)


def parse_peptide_cell(x) -> list[str]:
    """A cell holding several peptides: a Python/JSON list literal
    ("['AAK', 'LLR']"), or ';' / ',' / '|' / whitespace delimited."""
    if x is None or (isinstance(x, float) and pd.isna(x)):
        return []
    if isinstance(x, (list, tuple)):
        items = list(x)
    else:
        s = str(x).strip()
        if not s:
            return []
        if s.startswith("["):
            try:
                items = list(ast.literal_eval(s))
            except (ValueError, SyntaxError):
                items = re.split(r"[;,|\s]+", s.strip("[]"))
        else:
            items = re.split(r"[;,|\s]+", s)
    out = []
    for p in items:
        p = clean_peptide(str(p))
        if p:
            out.append(p)
    return out


def clean_peptide(p: str) -> str:
    """Strip modifications, flanking residues (K.PEPTIDE.R) and case."""
    p = re.sub(r"\[[^\]]*\]|\([^)]*\)", "", p.strip())   # [+15.99], (ox)
    if p.count(".") == 2:          # flanked notation K.PEPTIDE.R
        p = p.split(".")[1]
    return _STRIP.sub("", p.upper())


def load_query(table, *, protein_col="protein_id", peptide_col="peptides",
               sequence_col="sequence", gene_col=None, proteins_fasta=None,
               long=False, filter_expr=None, require_sequence=True) -> pd.DataFrame:
    """Normalize a protein/peptide table to protein_id, sequence, gene_name, peptides.

    long=True: one row per protein-peptide pair (e.g. a search engine's
    peptide or PSM report); peptides are collected per protein.
    proteins_fasta: take sequences from a FASTA keyed by protein_id instead of
    a column. filter_expr: a pandas .query() string applied first.
    """
    df = read_table(table) if not isinstance(table, pd.DataFrame) else table.copy()
    if filter_expr:
        df = df.query(filter_expr, engine="python")
    if long:
        df["_pep"] = df[peptide_col].map(clean_peptide)
        agg = {"_pep": lambda s: sorted(set(p for p in s if p))}
        if sequence_col in df.columns and not proteins_fasta:
            agg[sequence_col] = "first"
        if gene_col:
            agg[gene_col] = "first"
        df = df.groupby(protein_col, sort=False).agg(agg).reset_index()
        df = df.rename(columns={"_pep": "peptides"})
    else:
        df = df.drop_duplicates(protein_col).copy()
        df["peptides"] = df[peptide_col].map(parse_peptide_cell)
    if proteins_fasta:
        seqs = {a: s for a, _, s in read_fasta(proteins_fasta, gene_regex=None)}
        df["sequence"] = df[protein_col].map(seqs)
    elif sequence_col in df.columns:
        df["sequence"] = df[sequence_col]
    elif require_sequence:
        raise ValueError(f"no sequence column {sequence_col!r}; give --sequence-col or --proteins-fasta")
    else:
        df["sequence"] = ""
    out = pd.DataFrame({
        "protein_id": df[protein_col].astype(str),
        "sequence": df["sequence"].fillna("").astype(str).str.upper().str.replace("*", "", regex=False),
        "gene_name": df[gene_col].fillna("").astype(str) if gene_col else "",
        "peptides": df["peptides"],
    })
    missing = out.sequence.eq("")
    if require_sequence and missing.any():
        raise ValueError(f"{missing.sum()} proteins have no sequence, e.g. "
                         f"{out.protein_id[missing].head(3).tolist()}")
    return out.reset_index(drop=True)


def add_query_args(p):
    """Common CLI arguments for describing the query table."""
    g = p.add_argument_group("query proteins and peptides")
    g.add_argument("--query", required=True, type=Path,
                   help="table of proteins + detected peptides (CSV/TSV/.gz/.zip)")
    g.add_argument("--protein-col", default="protein_id")
    g.add_argument("--peptide-col", default="peptides",
                   help="peptide column: a list per protein (wide) or one per row (--long)")
    g.add_argument("--sequence-col", default="sequence")
    g.add_argument("--gene-col", default=None, help="optional gene-name column")
    g.add_argument("--proteins-fasta", default=None, type=Path,
                   help="take query sequences from this FASTA instead of --sequence-col")
    g.add_argument("--long", action="store_true",
                   help="one row per protein-peptide pair instead of one per protein")
    g.add_argument("--filter", default=None,
                   help="pandas query applied to the table first, e.g. \"Database != 'Swiss-Prot'\"")
    return g


def query_from_args(a, require_sequence=True) -> pd.DataFrame:
    return load_query(a.query, protein_col=a.protein_col, peptide_col=a.peptide_col,
                      sequence_col=a.sequence_col, gene_col=a.gene_col,
                      proteins_fasta=a.proteins_fasta, long=a.long, filter_expr=a.filter,
                      require_sequence=require_sequence)
