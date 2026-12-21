"""Write a tiny synthetic dataset to examples/data/ that exercises every command.

Three novel ORFs, chosen so that each filter has something to say:
  orf_uo   uoORF on chr1 (+), two exons; one peptide sits on the annotated main CDS
  orf_frag N-truncated form of a reference protein (same gene); one peptide is a non-tryptic fragment of it
  orf_neg  minus-strand ORF with a unique peptide and a same-mass twin elsewhere
"""
from pathlib import Path

import numpy as np

from peptape.ladder import theoretical_ladder

OUT = Path(__file__).resolve().parent / "data"
OUT.mkdir(exist_ok=True)
rng = np.random.default_rng(1)

# ---------------------------------------------------------------- proteins
orfs = {
    "orf_uo":   ("MSLLKPEPTIDEKAGGWVR", "GENEUO"),
    "orf_frag": ("MAAAAWVTDEFGHIKYYPEPR", "GENEA"),
    "orf_neg":  ("MTTQLLFPLVRNNSAYEK", "GENEN"),
}
peptides = {
    "orf_uo":   ["PEPTIDEK", "AGGWVR"],
    "orf_frag": ["AAAAWVTDEFGHIK", "YYPEPR"],
    "orf_neg":  ["QLLFPLVR", "NNSAYEK"],
}
with open(OUT / "query.tsv", "w") as fh:
    fh.write("protein_id\tgene_name\tsequence\tpeptides\n")
    for pid, (seq, gene) in orfs.items():
        fh.write(f"{pid}\t{gene}\t{seq}\t{';'.join(peptides[pid])}\n")

# reference proteome: a full-length GENEA protein (orf_frag is its N-truncation)
# and a protein with QLLPFLVR (same mass as QLLFPLVR)
(OUT / "reference.fasta").write_text(
    ">sp|P00001|GENEA_HUMAN Full length OS=Homo sapiens GN=GENEA\n"
    "MSTQLLKEEGAAAAWVTDEFGHIKLMNPQRSTVWYGG\n"
    ">sp|P00002|GENEB_HUMAN Other OS=Homo sapiens GN=GENEB\n"
    "MKRQLLPFLVRGGGSSTTK\n"
    ">sp|P00003|GENEC_HUMAN Unrelated OS=Homo sapiens GN=GENEC\n"
    "MDDDDKWWWWRYYYYK\n")

# ---------------------------------------------------------------- genome models
# orf_uo: 19 aa + stop = 60 nt over two exons on chr1 +; peptide AGGWVR (aa 13-19)
# falls in exon 2; 12 of its 18 nt overlap the annotated main CDS (chr1:2016-2400).
# orf_neg: 18 aa + stop = 57 nt, one exon on chr2 -.
gtf = [
    ("chr1", "ORFcaller", "CDS", 1001, 1030, "+", "orf_uo"),     # 30 nt = aa 0-9
    ("chr1", "ORFcaller", "CDS", 2001, 2030, "+", "orf_uo"),     # 30 nt = aa 10-18 + stop
    ("chr2", "ORFcaller", "CDS", 5001, 5057, "-", "orf_neg"),
]
with open(OUT / "orfs.gtf", "w") as fh:
    for c, s, f, a, b, st, tid in gtf:
        fh.write(f'{c}\t{s}\t{f}\t{a}\t{b}\t.\t{st}\t0\tgene_id "{tid}"; transcript_id "{tid}";\n')
with open(OUT / "annotation.gtf", "w") as fh:
    fh.write('chr1\tHAVANA\tCDS\t2016\t2400\t.\t+\t0\tgene_id "MAIN"; transcript_id "MAIN-201";\n')
    fh.write('chr2\tHAVANA\tCDS\t9000\t9300\t.\t-\t0\tgene_id "FAR"; transcript_id "FAR-201";\n')

# ---------------------------------------------------------------- spectra + PSMs
# one MGF, one PSM per peptide; ladders range from complete to sparse
psm_rows, mgf = [], []
scan = 100
for pid, peps in peptides.items():
    for k, pep in enumerate(peps):
        z = 2
        t, o, zz, mz = theoretical_ladder(pep, {i: 57.02146 for i, a in enumerate(pep) if a == "C"}, 0.0, 0.0, z)
        frac = [1.0, 0.45][k]                        # first peptide: full ladder; second: sparse
        keep = rng.random(len(mz)) < frac
        peaks = np.concatenate([mz[keep] * (1 + rng.uniform(-5e-6, 5e-6, keep.sum())),
                                rng.uniform(150, 1200, 40)])
        peaks.sort()
        mgf.append(f"BEGIN IONS\nTITLE=example.{scan}.{scan}.{z}\nSCANS={scan}\nCHARGE={z}+\n"
                   + "".join(f"{m:.5f} {rng.uniform(1e3, 1e5):.1f}\n" for m in peaks) + "END IONS\n")
        psm_rows.append((pep, pep, z, 30.0 - k, "example", scan))
        scan += 1
(OUT / "example.mgf").write_text("".join(mgf))
with open(OUT / "psms.tsv", "w") as fh:
    fh.write("peptide\tmodified_sequence\tcharge\tscore\tspectrum_file\tscan\n")
    for r in psm_rows:
        fh.write("\t".join(map(str, r)) + "\n")
print(f"wrote {OUT}")
