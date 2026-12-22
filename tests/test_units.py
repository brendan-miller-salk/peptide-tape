"""Unit tests on small synthetic inputs. Run: pytest tests/test_units.py"""
import numpy as np
import pandas as pd
import pytest

from peptape import calibrate as cb
from peptape import cds_overlap as co
from peptape import discriminate as dc
from peptape import io, ladder as ld
from peptape import specificity as sp
from peptape.count import run as count_run


# ------------------------------------------------------------------ io
def test_parse_peptide_cell():
    assert io.parse_peptide_cell("['AAK', 'LLR']") == ["AAK", "LLR"]
    assert io.parse_peptide_cell("AAK;LLR") == ["AAK", "LLR"]
    assert io.parse_peptide_cell("K.AAM[15.99]K.L") == ["AAMK"]
    assert io.parse_peptide_cell(np.nan) == []


# ---------------------------------------------------------------- count
def test_count_sites_collapse_met_and_nested():
    q = pd.DataFrame({"protein_id": ["a"], "peptides": [["MPEPTIDEK", "PEPTIDEK", "PEPTIDEKLLR", "GGGR"]]})
    r = count_run(q).iloc[0]
    assert r.n_peptides == 4 and r.n_sites == 2


# --------------------------------------------------------------- ladder
def _spectrum_for(peptide, mods, nterm, charge, keep=None):
    t, o, z, mz = ld.theoretical_ladder(peptide, mods, nterm, 0.0, charge)
    sel = np.ones(len(mz), bool) if keep is None else keep(t, o, z)
    return mz[sel]


def test_ladder_full_coverage():
    pep = "PEPTIDEK"
    obs = _spectrum_for(pep, {}, 0.0, 2)
    c = ld.score_psm(pep, {}, 0.0, 0.0, 2, obs)
    assert c["full_b"] and c["full_y"] and c["full_by_union"] and c["consec5"]
    assert c["by_union_coverage_pct"] == 100.0


def test_ladder_partial_and_union():
    pep = "PEPTIDEKAR"                                    # 9 cleavage sites
    obs = _spectrum_for(pep, {}, 0.0, 2, keep=lambda t, o, z: ((t == "b") & (o <= 4)) | ((t == "y") & (o <= 5)))
    c = ld.score_psm(pep, {}, 0.0, 0.0, 2, obs)
    assert not c["full_b"] and not c["full_y"]
    assert c["full_by_union"]                             # b1-4 + y1-5 cover sites 1-4 and 5-9
    assert c["longest_by_run"] == 5 and c["consec5"]


def test_ladder_reporter_window_masks_ions():
    pep = "GAGAK"
    obs = _spectrum_for(pep, {}, 0.0, 2)
    c_none = ld.score_psm(pep, {}, 0.0, 0.0, 2, obs, window=None)
    c_tmt = ld.score_psm(pep, {}, 0.0, 0.0, 2, obs, window=(125.5, 131.5))
    assert c_tmt["n_ions_matched"] <= c_none["n_ions_matched"]
    # b2 of GA = 129.07 sits in the TMT window
    assert c_none["full_b"] and not c_tmt["full_b"]


def test_ppm_tolerance():
    pep = "PEPTIDEK"
    obs = _spectrum_for(pep, {}, 0.0, 2) * (1 + 30e-6)      # 30 ppm off
    assert ld.score_psm(pep, {}, 0.0, 0.0, 2, obs, ppm=20)["n_ions_matched"] == 0
    assert ld.score_psm(pep, {}, 0.0, 0.0, 2, obs, ppm=40)["full_b"]


def test_mod_parsers_agree():
    m1, nt1, _ = ld.parse_fragpipe_mods("N-term(229.1629),4M(15.9949)", "PEPMK")
    p, m2, nt2, _ = ld.parse_modified_sequence("n[229.1629]PEPM[15.9949]K", "delta")
    p3, m3, nt3, _ = ld.parse_modified_sequence("n[230.1702]PEPM[147.0354]K", "total")
    assert p == p3 == "PEPMK" and m1 == m2 and nt1 == nt2
    assert abs(m3[3] - 15.9949) < 1e-3 and abs(nt3 - 229.1629) < 1e-3


def test_fragpipe_mod_residue_check():
    with pytest.raises(ValueError):
        ld.parse_fragpipe_mods("3C(57.02)", "PEPTIDE")


def test_candidate_lock_and_best_per_criterion():
    rows = pd.DataFrame({"peptide": ["AAK"] * 3, "charge": [2, 2, 3], "score": [10, 9, 8],
                         "form": ["f2", "f2", "f3"], "file": "x", "scan": [1, 2, 3],
                         "mods": [{}] * 3, "nterm": 0.0, "cterm": 0.0})
    assert len(ld.select_candidates(rows, 5, lock_to_top=True)) == 2
    assert len(ld.select_candidates(rows, 5, lock_to_top=False)) == 3
    scored = pd.DataFrame({"peptide": ["X", "X"], "candidate_rank": [1, 2],
                           "b_coverage_pct": [100, 50], "y_coverage_pct": [40, 100],
                           "by_union_coverage_pct": [100, 100], "longest_by_run": [3, 6],
                           "full_b": [True, False], "full_y": [False, True], "full_by_union": [True, True],
                           "consec5": [False, True]})
    b = ld.best_per_peptide(scored).iloc[0]
    assert b.full_b and b.full_y and b.consec5 and b.longest_by_run == 6


# ---------------------------------------------------------- specificity
@pytest.fixture
def ref_fasta(tmp_path):
    f = tmp_path / "ref.fasta"
    f.write_text(
        ">sp|P1|FULL_HUMAN Full protein OS=Homo sapiens GN=GENEA\n"
        "MSTQLLKAAAAWVTDEFGHIKLMNPQRSTVWY\n"
        ">sp|P2|OTHER_HUMAN Other OS=Homo sapiens GN=GENEB\n"
        "MKRWTSSGGYLPAEKFFFFR\n"
        ">sp|P3|THIRD_HUMAN Third OS=Homo sapiens GN=GENEC\n"
        "MAAAKDEFRQLLPFLVRGGG\n")
    return str(f)


def _classify(ref_fasta, peps, own="MXXXXXX", gene="GENEA", **kw):
    sp._init([ref_fasta], r"GN=(\S+)", sp.Settings(**kw))
    return sp.classify_protein(("q1", gene, own, peps))


def test_unique(ref_fasta):
    assert _classify(ref_fasta, ["NOTHEREPEPK"])["verdict"] == "unique"


def test_shared_tryptic(ref_fasta):
    r = _classify(ref_fasta, ["WTSSGGYLPAEK"], gene="GENEX")   # after K|R in P2, ends in K
    assert r["verdict"] == "shared" and r["enzyme_status"] == "enzymatic"


def test_fragment_same_vs_other_gene(ref_fasta):
    assert _classify(ref_fasta, ["AAAAWVTDEF"], gene="GENEA")["verdict"] == "frag_same"
    assert _classify(ref_fasta, ["AAAAWVTDEF"], gene="GENEZ")["verdict"] == "frag_other"


def test_il_equivalence(ref_fasta):
    r = _classify(ref_fasta, ["WTSSGGYIPAEK"], gene="GENEX")
    assert r["match_type"] == "identical_except_IL"


def test_same_mass_rearranged(ref_fasta):
    r = _classify(ref_fasta, ["QLLFPLVR"], gene="GENEX")        # FP <-> PF vs QLLPFLVR in P3
    assert r["verdict"] == "same_mass" and r["differences"] == "FP4-5PF"
    assert r["n_fragment_ions_that_distinguish"] > 0


def test_deamidation(ref_fasta):
    r = _classify(ref_fasta, ["AAAKNEFR"], gene="GENEX")         # N->D vs AAAKDEFR
    assert r["verdict"] == "deamid"


def test_met_clip(ref_fasta):
    # STQLLK starts at residue 2 after Met1 of P1 and ends in K
    assert _classify(ref_fasta, ["STQLLK"], gene="GENEX", met_clip=True)["verdict"] == "shared"
    assert _classify(ref_fasta, ["STQLLK"], gene="GENEX", met_clip=False)["verdict"] == "frag_other"


def test_self_excluded(ref_fasta):
    own = "MKRWTSSGGYLPAEKFFFFR"                                  # identical to P2
    assert _classify(ref_fasta, ["WTSSGGYLPAEK"], own=own, gene="GENEB")["verdict"] == "unique"


def test_partial(ref_fasta):
    r = _classify(ref_fasta, ["WTSSGGYLPAEK", "NOTHEREPEPK"], gene="GENEX")
    assert r["specificity"].endswith("(partial)") and r["peptides_with_match"] == "some"


# ---------------------------------------------------------- cds overlap
def test_peptide_blocks_plus_and_minus():
    blocks = [(100, 106), (200, 212)]                 # 18 nt = 6 aa, spliced after aa 2
    assert co.peptide_blocks(blocks, "+", 1, 3) == [(103, 106), (200, 203)]
    assert co.peptide_blocks(blocks, "-", 0, 2) == [(206, 212)]
    assert co.peptide_blocks(blocks, "-", 3, 6) == [(100, 106), (200, 203)]


def test_cds_overlap_end_to_end():
    query = pd.DataFrame({"protein_id": ["orf1"], "sequence": ["MAKLRG"],
                          "gene_name": [""], "peptides": [["AK", "LRG"]]})
    orfs = {"orf1": ("chr1", "+", [(100, 118)])}
    placed = co.place_peptides(query, orfs)
    merged = co.merge_intervals({"ann": ("chr1", "+", [(109, 150)])})
    summary, pep = co.run(placed, merged)
    assert summary.status.iloc[0] == "Some peptides"
    assert pep.set_index("peptide").overlap_nt.to_dict() == {"AK": 0, "LRG": 9}
    # opposite strand only counts with strand='both'
    merged_minus = co.merge_intervals({"ann": ("chr1", "-", [(100, 118)])})
    assert co.run(placed, merged_minus)[0].status.iloc[0] == "No peptides"
    assert co.run(placed, merged_minus, strand_mode="both")[0].status.iloc[0] == "All peptides"


# ------------------------------------------------------------- discriminate
def test_distinguishing_ions_isobaric_and_not():
    # I/L are the same mass: nothing can separate them
    assert dc.distinguishing_ions("PEPTIDEK", "PEPTLDEK") == []
    # identical sequences likewise
    assert dc.distinguishing_ions("ACDEK", "ACDEK") == []
    # I->V at position 5 of 8 moves every ion that spans the substitution
    names = [n for n, _, _ in dc.distinguishing_ions("PEPTIDEK", "PEPTVDEK")]
    assert names == ["b5", "b6", "b7", "y4", "y5", "y6", "y7"]


def test_distinguishing_ions_matches_specificity_count():
    """dc.distinguishing_ions must agree with specificity._n_distinguishing."""
    sp._R = {"S": sp.Settings()}                       # _n_distinguishing reads tolerance here
    for a, b in [("DSYVGEDAQSK", "DSYVGDEAQSK"),       # ED -> DE swap
                 ("MLVASIR", "MLVAISR"),
                 ("PEPTIDEK", "PEPTVDEK"),
                 ("ACDEK", "ACDEK"),
                 ("GGGAAHR", "GGQAHR"),              # different length: GG = Q
                 ("AGGLLDPR", "QGILDPR")]:           # AG = Q, plus I = L
        assert len(dc.distinguishing_ions(a, b)) == sp._n_distinguishing(a, b), (a, b)


def test_distinguishing_ions_different_length_twin():
    """Ions are compared by mass, not ordinal, when the twin is shorter.

    GGGAAHR vs GGQAHR: query b4 GGGA = twin b3 GGQ and query y5 GAAHR = twin
    y4 QAHR, so only b3 (GGG) and y4 (AAHR) belong to the query alone. The
    twin's same-ordinal ions there (GGQ, QAHR) are also query ions, so there
    is no twin-only ion to weigh against them.
    """
    disc = dc.distinguishing_ions("GGGAAHR", "GGQAHR")
    assert [n for n, _, _ in disc] == ["b3", "y4"]
    assert all(t is None for _, _, t in disc)
    # same length, nothing shared across ordinals: twin ion kept for weighing
    assert all(t is not None for _, _, t in dc.distinguishing_ions("PEPTIDEK", "PEPTVDEK"))


def test_discriminate_verdicts():
    """A peptide can be fully covered and still unresolved."""
    spec = pd.DataFrame([{
        "protein_id": "orf1", "gene_name": "G", "specificity": "Same-mass peptide elsewhere",
        "matched_entry_peptide": "K.PEPTIDEK.R", "twin_peptide": "K.PEPTVDEK.R",
        "twin_peptide_protein": "P1|OTHER:1-8"}])
    psms = pd.DataFrame(columns=["peptide", "charge", "file", "scan",
                                 "mods", "nterm", "cterm"])
    out = dc.run(spec, psms, [])
    assert out.n_discriminating.iloc[0] == 7
    assert out.discrimination_verdict.iloc[0] == "no spectrum scored"

    # a letter-identical twin: no ion differs, whatever the spectrum shows
    spec2 = spec.assign(twin_peptide="E.PEPTIDEK.S")
    out2 = dc.run(spec2, psms, [])
    assert out2.n_discriminating.iloc[0] == 0
    assert out2.discrimination_verdict.iloc[0].startswith("indistinguishable")


def test_discriminate_skips_unique():
    spec = pd.DataFrame([{"protein_id": "orf1", "gene_name": "G", "specificity": "Unique",
                          "matched_entry_peptide": "", "twin_peptide": "",
                          "twin_peptide_protein": ""}])
    psms = pd.DataFrame(columns=["peptide", "charge", "file", "scan", "mods", "nterm", "cterm"])
    assert len(dc.run(spec, psms, [])) == 0


def test_near_cognate_skips_short_peptides():
    """A 1-sub neighbour is near-certain by chance below 9 aa, so don't report it."""
    ref = {"P1": "AAAAAEAFELVRAAAAA", "P2": "MMMMMHQGVMVGMGQKDSYMMMMM"}
    # 7-mer: a real 1-sub neighbour exists, but it is below the length floor
    out = dc.nearest_in_reference_many(["EAFELLR"], ref, max_subs=1)
    assert out == {}
    # same peptide passes once the floor is lowered
    out = dc.nearest_in_reference_many(["EAFELLR"], ref, max_subs=1, min_len=7)
    assert [a for a, _, _ in out["EAFELLR"]] == ["P1"]
    # a long peptide is reported under the default floor
    out = dc.nearest_in_reference_many(["HQGVMVSMGQKDSY"], ref, max_subs=1)
    assert [a for a, _, _ in out["HQGVMVSMGQKDSY"]] == ["P2"]


def test_tight_window_is_measured_not_assumed():
    """Scattered hits are noise; a consistent offset is a real ion series.

    Ion trap error carries a systematic offset (one dataset: +0.115 Da), so a
    tight window centred on zero would reject real ions wholesale -- it tests
    calibration, not reality. The window is therefore measured per spectrum:
    centre = median error, half-width = TIGHT_MADS x MAD.

    The two cases this separates, both from real data:
      FANCI   6 ions, median +0.090, MAD 0.020  -> real, consistent
      ACTBP11 9 ions, median +0.178, MAD 0.031, and 0 in its own HCD spectrum
    """
    q, twin = "PEPTIDEK", "PEPTVDEK"
    disc = dc.distinguishing_ions(q, twin)
    assert disc, "fixture must have distinguishing ions"
    want = {(d[0][0], int(d[0][1:])) for d in disc}
    t, o, z, mz = ld.theoretical_ladder(q, {}, 0.0, 0.0, 2)
    singly = [(ti, int(oi), m) for ti, oi, zi, m in zip(t, o, z, mz) if zi == 1]

    peaks = []

    class _P(list):
        pass

    monkey = pytest.MonkeyPatch()
    monkey.setattr(ld.SpectrumSource, "get", lambda self, f, s: peaks)
    spec = pd.DataFrame([{
        "protein_id": "orf1", "gene_name": "G",
        "specificity": "Same-mass peptide elsewhere",
        "matched_entry_peptide": f"K.{q}.R", "twin_peptide": f"K.{twin}.R",
        "twin_peptide_protein": "P1|OTHER:1-8"}])
    psms = pd.DataFrame([{"peptide": q, "charge": 2, "file": "f", "scan": 1,
                          "mods": {}, "nterm": 0.0, "cterm": 0.0}])

    # (a) every ion offset by the SAME 0.2 Da: a miscalibrated run, not noise.
    # The measured window recentres on it, so these count.
    peaks[:] = [m + 0.2 for _, _, m in singly]
    r = dc.run(spec, psms, [], tol_da=0.3).iloc[0]
    assert r.n_observed_tight == len(disc)
    assert r.discrimination_verdict.startswith("resolved")
    # the per-ion errors are exposed, so consistency can be read off the row
    assert all(":+0.200" in part for part in r.discriminating_ion_errors.split(";"))
    assert r.discriminating_ion_mad < 1e-6
    assert "+0.2000+/-" in r.verify_windows

    # (b) the distinguishing ions scattered across the loose window, the rest
    # of the ladder accurate. The spread, not the offset, gives them away.
    jitter = [-0.21, 0.27, -0.15, 0.24, -0.26, 0.18, 0.12]
    peaks[:] = [m + (jitter[i % len(jitter)] if (ti, oi) in want else 0.0)
                for i, (ti, oi, m) in enumerate(singly)]
    r = dc.run(spec, psms, [], tol_da=0.3).iloc[0]
    assert r.n_observed_discriminating > r.n_observed_tight
    assert r.observed_loose_only_ions
    assert not r.discrimination_verdict.startswith("resolved")
    monkey.undo()


def test_tight_window_needs_enough_ions():
    """Too few ions to estimate a spread: do not invent a verdict from noise."""
    assert dc.tight_window([0.1, 0.1, 0.1]) is None          # under TIGHT_MIN_IONS
    centre, half = dc.tight_window([0.10, 0.11, 0.09, 0.10])
    assert abs(centre - 0.10) < 1e-9
    assert half >= dc.TIGHT_MIN_DA                            # floor applies


def test_calibrate_shape_tells_da_from_ppm():
    """An ion trap's error is flat in Da; an Orbitrap's is flat in ppm."""
    rng = np.random.default_rng(0)
    mz = rng.uniform(200, 1500, 400)
    rows, v = cb.shape(mz, rng.normal(0.12, 0.06, 400))           # ion trap
    assert v == "da" and len(rows) >= 2
    rows, v = cb.shape(mz, rng.normal(-2, 4, 400) * mz / 1e6)     # Orbitrap
    assert v == "ppm"
    rows, v = cb.shape(mz[:5], np.zeros(5))                        # too few
    assert v is None


def test_calibrate_sweep_shows_the_offset_trap():
    """A zero-centred window keeps few real ions when the error is offset,
    and decoy contamination rises monotonically with the MAD multiple."""
    rng = np.random.default_rng(1)
    mz = rng.uniform(200, 1500, 600)
    real = rng.normal(0.12, 0.06 * 1.4826, 600)
    dec = rng.uniform(-0.6, 0.6, 600)
    c, m = float(np.median(real)), float(np.median(np.abs(real - np.median(real))))
    rows = cb.sweep(mz, real, mz, dec, c, m)
    at = {(r["window"], r["value"]): r for r in rows}
    assert at[("mad", 2)]["real_frac"] > 0.75           # centred on the offset: keeps most
    assert at[("da", 0.05)]["real_frac"] < 0.3          # centred on zero: rejects most
    ratios = [at[("mad", k)]["decoy_per_real"] for k in cb.MAD_MULTIPLES]
    assert all(a <= b + 1e-12 for a, b in zip(ratios, ratios[1:]))


def test_calibrate_summarise_in_ppm_too():
    s = cb.summarise([0.01, 0.02, 0.03], mz=[1000.0, 1000.0, 1000.0])
    assert abs(s["centre_ppm"] - 20.0) < 1e-9
    assert s["mad_ppm"] > 0


def test_chance_by_length_runs_and_finds_planted_neighbour():
    ref = {"P1": "M" * 10 + "AAAAAAAK" + "M" * 10}
    df = cb.chance_by_length(ref, lengths=(7, 8), n=3, seed=0)
    assert list(df.length) == [7, 8] and (df.n_decoys == 3).all()
    assert df.chance_frac.between(0, 1).all()
