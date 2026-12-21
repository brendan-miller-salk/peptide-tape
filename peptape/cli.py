"""Command line: peptape {count,specificity,ladder,discriminate,cds-overlap,rollup} ..."""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import pandas as pd

from . import __version__
from .calibrate import DECOY_SHIFT_DA as cb_DECOY_SHIFT
from .discriminate import TIGHT_MADS
from .io import add_query_args, query_from_args, read_table


def _log(msg):
    print(msg, file=sys.stderr, flush=True)


def _spectra_files(paths):
    """mzML/MGF under the given files or directories, searched recursively."""
    out = []
    for d in paths:
        d = Path(d)
        out.extend(sorted(d.rglob("*")) if d.is_dir() else [d])
    return [p for p in out
            if p.name.lower().endswith((".mzml", ".mgf", ".mzml.gz", ".mgf.gz"))]


def _add_psm_args(s):
    """PSM table + spectra arguments shared by ladder, discriminate and calibrate."""
    s.add_argument("--psms", nargs="+", required=True, help="PSM table(s), e.g. FragPipe psm.tsv")
    s.add_argument("--preset", choices=["fragpipe", "generic"], default="generic")
    s.add_argument("--psm-filter", default=None,
                   help="pandas query on the raw PSM table, e.g. 'Purity >= 0.5'")
    for c in ("peptide", "charge", "score", "file", "scan", "modseq"):
        s.add_argument(f"--psm-{c}-col", default=None)
    s.add_argument("--mods-format", default=None, choices=["fragpipe", "delta", "total"],
                   help="fragpipe = Assigned Modifications; delta/total = bracketed masses in --psm-modseq-col")
    s.add_argument("--spectra", nargs="+", required=True, help="mzML/MGF files or directories")
    s.add_argument("--fixed-mod", nargs="*", default=["C=57.02146"],
                   help="RESIDUE=MASS or RESIDUE=tmt|tmtpro|itraq4|itraq8, added where no mod is assigned")


def _write(df, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)
    _log(f"wrote {path} ({len(df):,} rows)")


# ------------------------------------------------------------------ count
def cmd_count(a):
    from . import count
    q = query_from_args(a, require_sequence=False)
    _write(count.run(q, tuple(a.tiers)), a.out)


# ------------------------------------------------------------ specificity
def cmd_specificity(a):
    from . import specificity as sp
    q = query_from_args(a)
    s = sp.Settings(cleave_after=a.cleave_after, not_before=a.not_before, met_clip=not a.no_met_clip,
                    max_unit=a.max_unit, deamidation=not a.no_deamidation, ion_tol=a.ion_tol,
                    gene_cap=a.gene_cap, list_cap=a.list_cap)
    if a.legacy:
        s.met_clip, s.gene_cap = False, 8
    t0 = time.time()
    out = sp.run(q, [str(f) for f in a.reference], s, gene_regex=a.gene_regex, processes=a.processes, log=_log)
    _write(out, a.out)
    _write(pd.DataFrame(sp.DICTIONARY, columns=["column", "meaning"]),
           Path(a.out).with_name(Path(a.out).stem + "_dictionary.csv"))
    _log(out.specificity.value_counts().to_string())
    _log(f"{time.time() - t0:.0f} s")


# ----------------------------------------------------------------- ladder
def cmd_ladder(a):
    from . import ladder as ld
    q = query_from_args(a, require_sequence=False)
    wanted = {p for ps in q.peptides for p in ps}
    psm = pd.concat([read_table(p) for p in a.psms], ignore_index=True)
    if a.psm_filter:
        psm = psm.query(a.psm_filter, engine="python")
    norm = ld.normalize_psms(psm, a.preset, peptide=a.psm_peptide_col, charge=a.psm_charge_col,
                             score=a.psm_score_col, file=a.psm_file_col, scan=a.psm_scan_col,
                             modseq=a.psm_modseq_col, mods_format=a.mods_format,
                             **({"higher_better": False} if a.lower_score_better else {}))
    norm = norm[norm.peptide.isin(wanted)]
    _log(f"{len(norm):,} PSMs for {norm.peptide.nunique():,} of {len(wanted):,} query peptides")
    cands = ld.select_candidates(norm, a.max_candidates, lock_to_top=not a.no_lock)
    files = _spectra_files(a.spectra)
    window = ld.REPORTER_WINDOWS[a.label] if a.reporter_window is None else tuple(a.reporter_window)
    scored = ld.score_candidates(cands, ld.SpectrumSource(files), fixed=ld.parse_fixed(a.fixed_mod),
                                 ppm=a.ppm, window=window, consec=a.consec, tol_da=a.tol_da,
                                 max_frag_charge=a.max_frag_charge, log=_log)
    out = Path(a.outdir)
    _write(scored, out / "ladder_candidates.csv")
    per_pep = ld.best_per_peptide(scored, a.consec)
    _write(per_pep, out / "ladder_peptides.csv")
    _write(ld.rollup_proteins(q, per_pep, a.consec), out / "ladder_proteins.csv")


# ------------------------------------------------------------ discriminate
SEP_ = " | "


def cmd_discriminate(a):
    from . import discriminate as dc
    from . import ladder as ld
    spec = read_table(a.specificity)
    psm = pd.concat([read_table(p) for p in a.psms], ignore_index=True)
    if a.psm_filter:
        psm = psm.query(a.psm_filter, engine="python")
    keep = [c for c in (a.ppm_by_col,) if c and c in psm.columns]
    norm = ld.normalize_psms(psm, a.preset, peptide=a.psm_peptide_col, charge=a.psm_charge_col,
                             score=a.psm_score_col, file=a.psm_file_col, scan=a.psm_scan_col,
                             modseq=a.psm_modseq_col, mods_format=a.mods_format)
    for c in keep:                      # normalize_psms drops extra columns
        norm[c] = psm[c].values[:len(norm)] if len(psm) == len(norm) else None
    kv = lambda xs: {k: float(v) for k, v in (x.split("=", 1) for x in xs)} if xs else None
    near = None
    if a.reference:
        from .io import read_fasta
        seqs = {}
        for f in a.reference:
            for acc, gene, seq in read_fasta(f):
                seqs[acc] = seq
        _log(f"searching {len(seqs):,} reference sequences for near-cognates "
             f"(<= {a.max_subs} substitution(s))")
        # entry_peptides carry flanks ("R.PEP.K"); the reference holds bare
        # sequence, so strip them before comparing or nothing ever matches.
        rows = [(r, [ld.strip_flanks(x)
                     for x in str(getattr(r, "entry_peptides", "") or "").split(SEP_) if x])
                for r in spec.itertuples(index=False)]
        found = dc.nearest_in_reference_many(
            [b for _, peps in rows for b in peps], seqs, a.max_subs, log=_log)
        near = {}
        for r, peps in rows:
            for bare in peps:
                for acc, stretch, d in found.get(bare, ()):
                    # d == 0 is the peptide finding its own entry (or another
                    # copy of the same sequence); specificity already handles
                    # exact sharing, and a self-match is not a near-cognate.
                    if d == 0:
                        continue
                    near.setdefault(r.protein_id, []).append(
                        (bare, stretch, f"{acc} ({d} sub)"))
                    break               # nearest only
    out = dc.run(spec, norm, _spectra_files(a.spectra), ppm=a.ppm, ppm_by=kv(a.ppm_by),
                 tol_da=a.tol_da, tol_da_by=kv(a.tol_da_by),
                 by_col=a.ppm_by_col, fixed=ld.parse_fixed(a.fixed_mod),
                 tol=a.ion_tol, include_unique=a.include_unique or bool(a.reference),
                 near_twins=near, tight_mads=a.tight_mads, log=_log)
    _write(out, a.out)
    if len(out):
        _log(out.discrimination_verdict.str.split(":").str[0].value_counts().to_string())


# ------------------------------------------------------------ calibrate
def cmd_calibrate(a):
    from . import calibrate as cb
    from . import ladder as ld
    psm = pd.concat([read_table(p) for p in a.psms], ignore_index=True)
    if a.psm_filter:
        psm = psm.query(a.psm_filter, engine="python")
    norm = ld.normalize_psms(psm, a.preset, peptide=a.psm_peptide_col, charge=a.psm_charge_col,
                             score=a.psm_score_col, file=a.psm_file_col, scan=a.psm_scan_col,
                             modseq=a.psm_modseq_col, mods_format=a.mods_format)
    if a.ppm_by_col and a.ppm_by_col in psm.columns and len(psm) == len(norm):
        norm[a.ppm_by_col] = psm[a.ppm_by_col].values
    summ, sw, sh = cb.run(norm, _spectra_files(a.spectra), fixed=ld.parse_fixed(a.fixed_mod),
                          by_col=a.ppm_by_col, decoy_shift=a.decoy_shift,
                          mads=a.tight_mads, log=_log)
    out = Path(a.outdir)
    _write(summ, out / "calibration.csv")
    _write(sw, out / "calibration_sweep.csv")
    _write(sh, out / "calibration_shape.csv")
    if a.reference:
        from .io import read_fasta
        seqs = {}
        for f in a.reference:
            for acc, gene, seq in read_fasta(f):
                seqs[acc] = seq
        _log(f"near-cognate chance by length against {len(seqs):,} sequences "
             f"({a.n_decoys} random tryptic decoys per length)")
        ch = cb.chance_by_length(seqs, max_subs=a.max_subs, n=a.n_decoys, log=_log)
        _write(ch, out / "calibration_near_cognate_chance.csv")
        _log(ch.to_string(index=False))


# ------------------------------------------------------------ cds overlap
def cmd_cds(a):
    from . import cds_overlap as co
    q = query_from_args(a)
    if a.peptide_bed:
        placed = co.read_peptide_bed(a.peptide_bed, a.bed_name_sep)
    else:
        if a.orf_gtf:
            orfs = co.read_gtf_cds(a.orf_gtf, id_attr=a.orf_id_attr)
        else:
            orfs = co.read_bed12_cds(a.orf_bed)
        placed = co.place_peptides(q, orfs, log=_log)
    if a.annotated_cds_table:   # atlas regression: merged CDS per ORF, 'start-end;...'
        t = pd.read_csv(a.annotated_cds_table, usecols=["gene_id", "annotated_cds"])
        merged = {}
        for g, s in zip(t.gene_id, t.annotated_cds):
            cs = sorted(tuple(map(int, b.split("-"))) for b in s.split(";")) if isinstance(s, str) and s else []
            merged[g] = ([x for x, _ in cs], [y for _, y in cs])
        placed = placed[placed.protein_id.isin(merged)]
        summary, pep = co.run(placed, merged, min_overlap_nt=a.min_overlap_nt)
    else:
        recs = co.read_gtf_cds(a.annotation_gtf, id_attr=a.annotation_id_attr,
                               exclude_sources=set(a.exclude_source or []),
                               attr_filter=tuple(a.annotation_filter) if a.annotation_filter else None)
        merged = co.merge_intervals(recs, exclude_ids=set(q.protein_id) if not a.keep_self else ())
        summary, pep = co.run(placed, merged, strand_mode=a.strand, min_overlap_nt=a.min_overlap_nt)
    _write(summary, a.out)
    if a.peptides_out:
        _write(pep.assign(blocks=pep.blocks.map(lambda b: ";".join(f"{x}-{y}" for x, y in b) if b else "")),
               a.peptides_out)
    if a.bed_out:
        co.write_bed12(pep, a.bed_out)
        _log(f"wrote {a.bed_out}")
    _log(summary.status.value_counts().to_string())


# ----------------------------------------------------------------- rollup
def cmd_rollup(a):
    from . import rollup
    _write(rollup.run({"counts": a.counts, "ladder": a.ladder, "specificity": a.specificity,
                       "cds_overlap": a.cds_overlap}), a.out)


def main(argv=None):
    p = argparse.ArgumentParser(prog="peptape", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("count", help="peptides per protein (distinct sequences and independent sites)")
    add_query_args(s)
    s.add_argument("--tiers", type=int, nargs="+", default=[2, 3, 4])
    s.add_argument("--out", required=True)
    s.set_defaults(func=cmd_count)

    s = sub.add_parser("specificity", help="could another reference protein explain the peptides?")
    add_query_args(s)
    s.add_argument("--reference", nargs="+", required=True, type=Path,
                   help="reference proteome FASTA(s), e.g. UniProt incl. isoforms (+ contaminants)")
    s.add_argument("--gene-regex", default=r"GN=(\S+)", help="header regex for the gene name (group 1)")
    s.add_argument("--cleave-after", default="KR")
    s.add_argument("--not-before", default="", help="'P' to apply the proline rule")
    s.add_argument("--no-met-clip", action="store_true", help="do not treat residue 2 after Met1 as a cleavage site")
    s.add_argument("--max-unit", type=int, default=2, help="residues per same-composition swap unit")
    s.add_argument("--no-deamidation", action="store_true")
    s.add_argument("--ion-tol", type=float, default=0.005, help="Da, for distinguishing-ion counts")
    s.add_argument("--gene-cap", type=int, default=None, help="decide same-gene on the first N genes only")
    s.add_argument("--list-cap", type=int, default=8)
    s.add_argument("--legacy", action="store_true", help="atlas settings: no Met clip, same-gene from first 8 genes")
    s.add_argument("--processes", type=int, default=1)
    s.add_argument("--out", required=True)
    s.set_defaults(func=cmd_specificity)

    s = sub.add_parser("ladder", help="b/y fragment-ion ladder coverage from PSMs + spectra")
    add_query_args(s)
    _add_psm_args(s)
    s.add_argument("--lower-score-better", action="store_true", help="e.g. q-value or PEP as the score")
    s.add_argument("--label", choices=["none", "tmt", "tmtpro", "itraq4", "itraq8"],
                   default="none", help="sets the reporter-ion window that is masked")
    s.add_argument("--reporter-window", type=float, nargs=2, default=None, metavar=("LO", "HI"))
    s.add_argument("--ppm", type=float, default=20.0)
    s.add_argument("--tol-da", type=float, default=None,
                   help="absolute fragment tolerance in Da, instead of --ppm; "
                        "ion trap error is roughly constant in Da, e.g. 0.3")
    s.add_argument("--max-frag-charge", type=int, default=None, help="default: precursor charge - 1 (min 1)")
    s.add_argument("--consec", type=int, default=5, help="run length for the consecutive-ion criterion")
    s.add_argument("--max-candidates", type=int, default=5)
    s.add_argument("--no-lock", action="store_true", help="do not restrict candidates to the top PSM's charge/form")
    s.add_argument("--outdir", required=True)
    s.set_defaults(func=cmd_ladder)

    s = sub.add_parser("discriminate",
                       help="which b/y ions separate an ambiguous peptide from its twin, and were they seen?")
    s.add_argument("--specificity", required=True, help="specificity output (CSV/TSV)")
    _add_psm_args(s)
    s.add_argument("--ppm", type=float, default=20.0)
    s.add_argument("--ppm-by", nargs="*", default=None, metavar="KEY=PPM",
                   help="per-group tolerance, e.g. hcd=20, with --ppm-by-col")
    s.add_argument("--tol-da", type=float, default=None,
                   help="absolute tolerance in Da instead of --ppm")
    s.add_argument("--tol-da-by", nargs="*", default=None, metavar="KEY=DA",
                   help="per-group absolute tolerance, e.g. cid=0.3, with --ppm-by-col; "
                        "wins over --ppm-by for that key")
    s.add_argument("--ppm-by-col", default=None,
                   help="PSM column holding the --ppm-by key (e.g. an acquisition-mode column)")
    s.add_argument("--ion-tol", type=float, default=0.005,
                   help="Da; two ions count as the same mass within this")
    s.add_argument("--reference", nargs="*", default=None,
                   help="reference FASTA(s): also check entries specificity called Unique "
                        "against their nearest same-length stretch, which catches "
                        "near-cognates a same-mass search cannot see")
    s.add_argument("--max-subs", type=int, default=1,
                   help="with --reference: how many substitutions still count as near")
    s.add_argument("--tight-mads", type=float, default=TIGHT_MADS,
                   help="how many MADs from the measured error centre an ion may sit and "
                        "still count as real; centre and MAD are measured per --ppm-by-col "
                        "group from the ions matched, so an offset ion trap is handled. "
                        "Derive it for your instrument with `peptape calibrate`")
    s.add_argument("--include-unique", action="store_true",
                   help="keep Unique entries in the output even without --reference")
    s.add_argument("--out", required=True)
    s.set_defaults(func=cmd_discriminate)

    s = sub.add_parser("calibrate",
                       help="measure fragment mass error and derive the tolerances from your data")
    _add_psm_args(s)
    s.add_argument("--group-col", "--ppm-by-col", dest="ppm_by_col", default=None,
                   help="PSM column to calibrate separately by, e.g. an acquisition-mode column "
                        "(same column discriminate's --ppm-by-col uses)")
    s.add_argument("--decoy-shift", type=float, default=cb_DECOY_SHIFT,
                   help="Da the whole ladder is moved to make the decoy control; "
                        "any mass no real fragment differs by")
    s.add_argument("--tight-mads", type=float, default=TIGHT_MADS,
                   help="MAD multiple to report the verification window at")
    s.add_argument("--reference", nargs="*", default=None,
                   help="reference FASTA(s): also measure how often a random peptide of each "
                        "length finds a near-cognate by chance (the --reference length floor)")
    s.add_argument("--max-subs", type=int, default=1)
    s.add_argument("--n-decoys", type=int, default=40, help="random peptides per length")
    s.add_argument("--outdir", required=True)
    s.set_defaults(func=cmd_calibrate)

    s = sub.add_parser("cds-overlap", help="do peptides sit on annotated CDS nucleotides?")
    add_query_args(s)
    g = s.add_mutually_exclusive_group(required=True)
    g.add_argument("--orf-gtf", help="GTF of the query ORFs' CDS")
    g.add_argument("--orf-bed", help="BED12 of the query ORFs (name = protein_id; thick = CDS)")
    g.add_argument("--peptide-bed", help="pre-placed peptides, BED12 name '<protein_id>|<PEPTIDE>'")
    s.add_argument("--orf-id-attr", default="transcript_id", help="GTF attribute equal to protein_id")
    s.add_argument("--bed-name-sep", default="|")
    a2 = s.add_mutually_exclusive_group(required=True)
    a2.add_argument("--annotation-gtf", help="reference annotation GTF (e.g. GENCODE)")
    a2.add_argument("--annotated-cds-table", help="atlas regression only: smorf_flank_structure.csv")
    s.add_argument("--annotation-id-attr", default="transcript_id")
    s.add_argument("--exclude-source", nargs="*", help="GTF sources that are not annotation (e.g. your ORF caller)")
    s.add_argument("--annotation-filter", nargs=2, metavar=("ATTR", "REGEX"),
                   help="keep only annotation CDS whose ATTR matches REGEX, e.g. tag 'Ensembl_canonical'")
    s.add_argument("--keep-self", action="store_true", help="do not drop annotation records whose id is a query id")
    s.add_argument("--strand", choices=["same", "both"], default="same")
    s.add_argument("--min-overlap-nt", type=int, default=1)
    s.add_argument("--out", required=True)
    s.add_argument("--peptides-out", help="per-peptide table with genomic blocks")
    s.add_argument("--bed-out", help="placed peptides as BED12")
    s.set_defaults(func=cmd_cds)

    s = sub.add_parser("rollup", help="join per-protein outputs into one table")
    for n in ("counts", "ladder", "specificity", "cds-overlap"):
        s.add_argument(f"--{n}", type=Path, default=None)
    s.add_argument("--out", required=True)
    s.set_defaults(func=cmd_rollup)

    a = p.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
