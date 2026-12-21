"""Peptide specificity: could another protein in a reference proteome explain
the peptides credited to a query protein?

Each detected peptide is searched, I = L, against every reference sequence
except those identical to the query protein itself. The first hit wins, in
this order:
  identical             the same peptide (identical_except_IL if only via I/L)
  same_mass_rearranged  one 1- or 2-residue unit swapped for a unit of identical
                        elemental composition (e.g. GG <-> N, FP <-> PF)
  deamidation           a single N->D or Q->E
For each hit, the enzyme status of the matching stretch in the reference
protein says whether the search could have generated it from that protein
(enzymatic) or only as a proteolytic fragment (semi/non-enzymatic).

Ported from the atlas's make_peptide_flags.py + add_twin_peptides.py, merged
into one pass. Differences from the atlas defaults, each switchable back for
regression (see --legacy):
  * initiator-Met clipping: a stretch starting at residue 2 after an initial M
    counts as an enzymatic N-terminus (the atlas search used clip_nTerm_M but
    the atlas flags did not apply it).
  * same-gene is decided on all matching genes, not the first 8 alphabetically.
"""
from __future__ import annotations

import bisect
import difflib
import itertools
import os
from dataclasses import dataclass, field
from multiprocessing import get_context

import numpy as np
import pandas as pd

from .io import read_fasta

# ------------------------------------------------------------ chemistry
COMP = {"G": (2, 3, 1, 1, 0), "A": (3, 5, 1, 1, 0), "S": (3, 5, 1, 2, 0), "P": (5, 7, 1, 1, 0),
        "V": (5, 9, 1, 1, 0), "T": (4, 7, 1, 2, 0), "C": (3, 5, 1, 1, 1), "L": (6, 11, 1, 1, 0),
        "I": (6, 11, 1, 1, 0), "N": (4, 6, 2, 2, 0), "D": (4, 5, 1, 3, 0), "Q": (5, 8, 2, 2, 0),
        "K": (6, 12, 2, 1, 0), "E": (5, 7, 1, 3, 0), "M": (5, 9, 1, 1, 1), "H": (6, 7, 3, 1, 0),
        "F": (9, 9, 1, 1, 0), "R": (6, 12, 4, 1, 0), "Y": (9, 9, 1, 2, 0), "W": (11, 10, 2, 1, 0)}
MONO = {"G": 57.02146, "A": 71.03711, "S": 87.03203, "P": 97.05276, "V": 99.06841,
        "T": 101.04768, "C": 103.00919, "L": 113.08406, "I": 113.08406, "N": 114.04293,
        "D": 115.02694, "Q": 128.05858, "K": 128.09496, "E": 129.04259, "M": 131.04049,
        "H": 137.05891, "F": 147.06841, "R": 156.10111, "Y": 163.06333, "W": 186.07931}


def _equiv_units(max_unit=2):
    csum = lambda s: tuple(sum(COMP[a][i] for a in s) for i in range(5))
    aa = [a for a in COMP if a != "I"]
    units = [u for w in range(1, max_unit + 1) for u in map("".join, itertools.product(aa, repeat=w))]
    groups = {}
    for u in units:
        groups.setdefault(csum(u), []).append(u)
    return {u: [v for v in groups[csum(u)] if v != u] for u in units if len(groups[csum(u)]) > 1}


SEVERITY = {"identical": 4, "identical_except_IL": 3, "same_mass_rearranged": 2, "deamidation": 1, "unique": 0}
INTERP = {
    "unique": "Supported: peptides unique to this entry",
    "shared": "Ambiguous: peptide shared with another protein",
    "frag_same": "Ambiguous: could be a fragment of the full-length protein from the same gene",
    "frag_other": "Ambiguous: could be a fragment of a different protein",
    "same_mass": "Ambiguous: same-mass peptide in another protein; fragment ions may separate them",
    "deamid": "Mostly supported: differs only by a deamidation-like mass match",
    "none": "No MS evidence",
}
SHORT = {"unique": "Unique", "shared": "Shared peptide", "frag_same": "Possible fragment · same gene",
         "frag_other": "Possible fragment · other protein", "same_mass": "Same-mass peptide elsewhere",
         "deamid": "Deamidation-only match", "none": "No MS evidence"}


@dataclass
class Settings:
    cleave_after: str = "KR"          # trypsin
    not_before: str = ""              # "P" for the proline rule (atlas: none)
    met_clip: bool = True             # residue 2 after initiator Met is an enzymatic N-terminus
    max_unit: int = 2                 # residues per swappable same-composition unit
    deamidation: bool = True
    ion_tol: float = 0.005            # Da, for counting distinguishing b/y ions
    gene_cap: int | None = None       # atlas legacy: 8
    list_cap: int = 8                 # matching genes listed in the output
    equiv: dict = field(default_factory=dict)


# ------------------------------------------------------------ reference
_R = {}   # per-process reference (filled by _init)


def _init(fastas, gene_regex, settings):
    names, accs, seqs = [], [], []
    for f in fastas:
        for acc, gene, seq in read_fasta(f, gene_regex):
            names.append(gene); accs.append(acc); seqs.append(seq.upper())
    ref = pd.DataFrame({"name": names, "acc": accs, "seq": seqs}).drop_duplicates("seq")
    seqs = ref.seq.tolist()
    il = [s.replace("I", "L") for s in seqs]
    settings.equiv = _equiv_units(settings.max_unit)
    _R.update(names=ref.name.tolist(), accs=ref.acc.tolist(), seqs=seqs, il=il,
              bigIL="|".join(il), bigLT="|".join(seqs),
              offs=list(np.cumsum([0] + [len(s) + 1 for s in seqs[:-1]])), S=settings)
    return len(seqs)


def _find(q, letters, own):
    """[(ref index, 0-based start)] of q in the reference, skipping the query's own sequence."""
    big = _R["bigLT"] if letters else _R["bigIL"]
    pool = _R["seqs"] if letters else _R["il"]
    out, i = [], big.find(q)
    while i >= 0:
        k = bisect.bisect_right(_R["offs"], i) - 1
        if pool[k] != own:
            out.append((k, i - _R["offs"][k]))
        i = big.find(q, i + 1)
    return out


def _enzyme_status(s, i, j):
    S = _R["S"]
    prev = s[i - 1] if i > 0 else "^"
    nxt = s[j] if j < len(s) else "$"
    n_ok = (prev == "^" or (prev in S.cleave_after and s[i] not in S.not_before)
            or (S.met_clip and i == 1 and s[0] == "M"))
    c_ok = nxt == "$" or (s[j - 1] in S.cleave_after and nxt not in S.not_before)
    return "enzymatic" if n_ok and c_ok else ("semi-enzymatic" if n_ok or c_ok else "non-enzymatic")


_RANK = {"enzymatic": 0, "semi-enzymatic": 1, "non-enzymatic": 2}


def _variants(q):
    S = _R["S"]
    yield "identical", q
    for i in range(len(q)):
        for w in range(1, S.max_unit + 1):
            for v in S.equiv.get(q[i:i + w], []):
                yield "same_mass_rearranged", q[:i] + v + q[i + w:]
    if S.deamidation:
        for i, a in enumerate(q):
            if a in "NQ":
                yield "deamidation", q[:i] + ("D" if a == "N" else "E") + q[i + 1:]


def _n_distinguishing(p, q):
    def ions(s):
        c = np.cumsum([MONO[a] for a in s])
        return c[:-1], c[-1] - c[:-1]
    bp, yp = ions(p); bq, yq = ions(q)
    tol = _R["S"].ion_tol
    f = lambda A, B: int(sum(np.all(np.abs(a - B) > tol) for a in A))
    return f(bp, bq) + f(yp, yq)


def _ctx(s, i, j):
    return f"{s[i - 1] if i > 0 else '^'}.{s[i:j]}.{s[j] if j < len(s) else '$'}"


def _diff(p, t):
    if len(p) != len(t):
        ops = difflib.SequenceMatcher(None, p, t, autojunk=False).get_opcodes()
        return ",".join(f"{p[a:b]}{a + 1}{'' if b - a == 1 else '-' + str(b)}{t[c:d]}"
                        for tag, a, b, c, d in ops if tag != "equal") or "none"
    out, i = [], 0
    while i < len(p):
        if p[i] == t[i]:
            i += 1
            continue
        j = i
        while j < len(p) and p[j] != t[j]:
            j += 1
        out.append(f"{p[i:j]}{i + 1}{'' if j - i == 1 else '-' + str(j)}{t[i:j]}")
        i = j
    return ",".join(out) if out else "none"


def n_sites(peps):
    """Non-overlapping peptide locations (Met+/- and nested peptides collapsed)."""
    sites = []
    for p in sorted(set(peps), key=len, reverse=True):
        core = p[1:] if p.startswith("M") else p
        if not any(core in s or s in core for s in sites):
            sites.append(core)
    return len(sites)


def classify_protein(args):
    pid, gene, own, peps = args
    S = _R["S"]
    base = {"protein_id": pid, "gene_name": gene, "sequence": own}
    if not peps:
        return {**base, "verdict": "none", "specificity": SHORT["none"], "interpretation": INTERP["none"],
                "n_peptides": 0, "n_independent_peptide_sites": 0}
    ownIL = own.replace("I", "L")
    kinds, genes, twins, stats, nd = [], set(), [], [], []
    for p in peps:
        q = p.replace("I", "L")
        kind, hits, var = "unique", [], ""
        for k, v in _variants(q):
            hits = _find(v, False, ownIL)
            if hits:
                kind, var = k, v
                if k == "identical" and not _find(p, True, own):
                    kind = "identical_except_IL"
                break
        kinds.append(kind)
        if not hits:
            continue
        genes |= {_R["names"][k] for k, _ in hits}
        best = min(hits, key=lambda h: (_RANK[_enzyme_status(_R["seqs"][h[0]], h[1], h[1] + len(var))], h[0]))
        k, i = best
        j = i + len(var)
        s = _R["seqs"][k]
        st = _enzyme_status(s, i, j)
        stats.append(st)
        nd.append(_n_distinguishing(q, var))   # reported only for same-mass entries (atlas rule)
        i0 = own.find(p)
        twins.append((_ctx(own, i0, i0 + len(p)) if i0 >= 0 else p, _ctx(s, i, j),
                      _diff(p, s[i:j]), f"{_R['accs'][k]}|{_R['names'][k]}:{i + 1}-{j}", st))

    matched = [k for k in kinds if k != "unique"]
    if not matched:
        match = "unique"
    elif set(matched) <= {"identical", "identical_except_IL"}:
        match = "identical_except_IL" if all(k == "identical_except_IL" for k in matched) else "identical"
    else:
        match = max(matched, key=SEVERITY.get)
    some = bool(matched) and len(matched) < len(peps)
    ts = next((t for t in ("enzymatic", "semi-enzymatic", "non-enzymatic") if t in stats), "")
    glist = sorted(genes)
    pool = glist[:S.gene_cap] if S.gene_cap else glist
    same_gene = bool(gene) and gene in pool

    if match == "unique":
        v = "unique"
    elif match in ("identical", "identical_except_IL"):
        v = "shared" if ts == "enzymatic" else ("frag_same" if same_gene else "frag_other")
    elif match == "same_mass_rearranged":
        v = "same_mass"
    else:
        v = "deamid"
    interp = INTERP[v] + (" (only some peptides; others unique)" if some else "")
    allp = []
    for p in peps:
        i0 = own.find(p)
        allp.append(_ctx(own, i0, i0 + len(p)) if i0 >= 0 else p)
    J = lambda c: " | ".join(t[c] for t in twins)
    return {**base, "verdict": v, "specificity": SHORT[v] + (" (partial)" if some else ""),
            "interpretation": interp, "match_type": match,
            "peptides_with_match": "" if match == "unique" else ("some" if some else "all"),
            "matching_genes": ";".join(glist[:S.list_cap]),
            "n_matching_genes": len(glist),
            "matching_is_same_gene": "" if not glist else ("yes" if same_gene else "no"),
            "enzyme_status": ts,
            "n_fragment_ions_that_distinguish": min(nd) if (nd and match == "same_mass_rearranged") else np.nan,
            "n_peptides": len(peps), "n_independent_peptide_sites": n_sites(peps),
            "min_peptide_len": min(map(len, peps)),
            "entry_peptides": " | ".join(allp), "matched_entry_peptide": J(0), "twin_peptide": J(1),
            "differences": J(2), "twin_peptide_protein": J(3), "twin_peptide_enzyme_status": J(4)}


def run(query: pd.DataFrame, reference_fastas, settings: Settings, gene_regex=r"GN=(\S+)",
        processes=1, log=print) -> pd.DataFrame:
    jobs = [(r.protein_id, r.gene_name, r.sequence, list(r.peptides)) for r in query.itertuples(index=False)]
    if processes <= 1:
        n = _init(reference_fastas, gene_regex, settings)
        log(f"reference: {n:,} distinct sequences; {len(jobs):,} query proteins")
        rows = [classify_protein(j) for j in jobs]
    else:
        ctx = get_context("spawn")
        log(f"{len(jobs):,} query proteins on {processes} processes (each loads the reference)")
        with ctx.Pool(processes, initializer=_init, initargs=(reference_fastas, gene_regex, settings)) as pool:
            rows = pool.map(classify_protein, jobs, chunksize=max(1, len(jobs) // (processes * 20)))
    cols = ["protein_id", "gene_name", "specificity", "verdict", "interpretation", "entry_peptides",
            "matched_entry_peptide", "twin_peptide", "differences", "twin_peptide_protein",
            "twin_peptide_enzyme_status", "match_type", "peptides_with_match", "matching_genes",
            "n_matching_genes", "matching_is_same_gene", "enzyme_status",
            "n_fragment_ions_that_distinguish", "n_peptides", "n_independent_peptide_sites",
            "min_peptide_len", "sequence"]
    return pd.DataFrame(rows).reindex(columns=cols)


DICTIONARY = [
    ("specificity", "Short verdict: Unique; Shared peptide; Possible fragment · same gene / other protein; "
                    "Same-mass peptide elsewhere; Deamidation-only match; No MS evidence. '(partial)' = only some peptides match"),
    ("verdict", "Machine code of the verdict: unique, shared, frag_same, frag_other, same_mass, deamid, none"),
    ("interpretation", "Verdict in words (atlas wording)"),
    ("entry_peptides", "All detected peptides, as prev.PEPTIDE.next within the query protein (^ start, $ end)"),
    ("matched_entry_peptide", "Peptides that match another protein (' | ' separated; same order in the twin columns)"),
    ("twin_peptide", "The matching stretch in the other protein, prev.PEPTIDE.next"),
    ("differences", "Residue differences query->twin, e.g. I3L, GA4-5Q; 'none' = letter-identical"),
    ("twin_peptide_protein", "accession|gene:start-end of the protein carrying the twin (most enzymatic occurrence)"),
    ("twin_peptide_enzyme_status", "Whether the enzyme releases the twin from that protein"),
    ("match_type", "identical, identical_except_IL, same_mass_rearranged, deamidation, unique (most severe over peptides)"),
    ("peptides_with_match", "all / some peptides have a match"),
    ("matching_genes", "Genes (or accessions) of matching reference proteins, first N alphabetically"),
    ("n_matching_genes", "Number of distinct matching genes"),
    ("matching_is_same_gene", "yes = a matching protein carries the query's gene_name"),
    ("enzyme_status", "Best status over matches: enzymatic (shared peptide) / semi- / non-enzymatic (fragment)"),
    ("n_fragment_ions_that_distinguish", "Same-mass matches only: b/y ions whose mass differs (0 = spectra cannot separate)"),
    ("n_independent_peptide_sites", "Non-overlapping peptide locations (Met+/- and nested collapsed)"),
]
