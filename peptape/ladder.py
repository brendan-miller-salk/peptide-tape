"""Fragment-ion (b/y ladder) coverage of PSMs, independent of search engine
and of any spectrum predictor.

For each PSM: build the theoretical b/y ladder of the modified peptide, match
every ion to its nearest observed peak within a ppm tolerance, and summarize
which backbone cleavage sites are evidenced. Ported from the atlas's
prosit_pipeline.py (theoretical_by_ladder, match_ladder, coverage_stats)
without the PROSIT pass, so every candidate PSM gets a ladder.

Per peptide, each criterion takes its best value over the candidate PSMs
independently (full_b and full_y may come from different PSMs), as in the
atlas dashboard. A protein passes a criterion if any of its peptides does.
"""
from __future__ import annotations

import re
from collections import defaultdict

import numpy as np
import pandas as pd

PROTON = 1.007276
H2O = 18.010565
# Monoisotopic residue masses, identical to pyteomics.mass.std_aa_mass (which the
# atlas used): ions at the ppm edge flip if these are rounded.
AA_MASS = {"G": 57.02146372057, "A": 71.03711378471, "S": 87.03202840427, "P": 97.05276384885,
           "V": 99.06841391299, "T": 101.04767846841, "C": 103.00918478471, "L": 113.08406397713,
           "I": 113.08406397713, "N": 114.04292744114, "D": 115.02694302383, "Q": 128.05857750528,
           "K": 128.094963014, "E": 129.04259308797, "M": 131.04048491299, "H": 137.05891185845,
           "F": 147.06841391299, "R": 156.1011110236, "Y": 163.06332853255, "W": 186.07931294986,
           "U": 150.95363508471, "O": 237.14772686285}

# Reporter-ion windows whose peaks are dropped before matching (and whose
# theoretical ions count as unmatched). None for label-free data.
REPORTER_WINDOWS = {"none": None, "tmt": (125.5, 131.5), "tmtpro": (125.5, 134.5),
                    "itraq4": (113.5, 117.5), "itraq8": (112.5, 121.5)}
LABEL_MASS = {"tmt": 229.16293, "tmtpro": 304.20715, "itraq4": 144.10206, "itraq8": 304.20536}

# ---------------------------------------------------------------- modifications
_FP_RES = re.compile(r"^(\d+)([A-Z])\((-?\d+(?:\.\d+)?)\)$")
_FP_NT = re.compile(r"^N-term\((-?\d+(?:\.\d+)?)\)$")
_FP_CT = re.compile(r"^C-term\((-?\d+(?:\.\d+)?)\)$")
_BRACKET = re.compile(r"\[([+-]?\d+(?:\.\d+)?)\]")


def parse_fragpipe_mods(s, peptide):
    """FragPipe 'Assigned Modifications': '14C(57.0215),N-term(229.1629),6M(15.9949)'.
    Returns ({0-based pos: delta}, nterm_delta, cterm_delta)."""
    mods, nt, ct = {}, 0.0, 0.0
    if isinstance(s, str):
        for tok in (t.strip() for t in s.split(",")):
            if not tok:
                continue
            if m := _FP_RES.match(tok):
                pos = int(m.group(1)) - 1
                if not 0 <= pos < len(peptide) or peptide[pos] != m.group(2):
                    raise ValueError(f"mod {tok!r} does not fit {peptide}")
                mods[pos] = mods.get(pos, 0.0) + float(m.group(3))
            elif m := _FP_NT.match(tok):
                nt += float(m.group(1))
            elif m := _FP_CT.match(tok):
                ct += float(m.group(1))
            else:
                raise ValueError(f"unparsed modification token {tok!r}")
    return mods, nt, ct


def strip_flanks(s):
    """'K.PEP.R' -> 'PEP'. Leaves a sequence without flanks untouched."""
    s = str(s).strip()
    if s.count(".") >= 2 and re.match(r"^[A-Z-]\.", s):
        return s.split(".", 1)[1].rsplit(".", 1)[0]
    return s


def parse_modified_sequence(s, mass_kind="delta"):
    """Bracketed masses after residues: 'n[229.16]PEPM[15.99]K' or '[+229.16]-PEPM[+15.99]K'.
    mass_kind='total' when the bracket holds the modified residue's total mass
    (FragPipe 'Modified Peptide' style, e.g. M[147.0354]).
    Returns (peptide, {pos: delta}, nterm_delta, cterm_delta)."""
    s = strip_flanks(s)
    nt = ct = 0.0
    if m := re.match(r"^n?\[([+-]?\d+(?:\.\d+)?)\]-?", s):
        v = float(m.group(1))
        nt = v - (1.007825 if mass_kind == "total" else 0.0)
        s = s[m.end():]
    if m := re.search(r"-?c\[([+-]?\d+(?:\.\d+)?)\]$", s):
        v = float(m.group(1))
        ct = v - (17.00274 if mass_kind == "total" else 0.0)
        s = s[:m.start()]
    pep, mods = [], {}
    i = 0
    while i < len(s):
        ch = s[i]
        if ch.isalpha():
            pep.append(ch.upper())
            i += 1
        elif ch == "[":
            j = s.index("]", i)
            v = float(s[i + 1:j])
            pos = len(pep) - 1
            mods[pos] = mods.get(pos, 0.0) + (v - AA_MASS[pep[pos]] if mass_kind == "total" else v)
            i = j + 1
        else:
            i += 1
    return "".join(pep), mods, nt, ct


def apply_fixed_mods(peptide, mods, fixed):
    """fixed: {'C': 57.02146, 'K': 229.16293}; added only where no mod is assigned."""
    out = dict(mods)
    for i, a in enumerate(peptide):
        if i not in out and a in fixed:
            out[i] = fixed[a]
    return out


# ---------------------------------------------------------------- ladder
def theoretical_ladder(peptide, mods, nterm=0.0, cterm=0.0, precursor_charge=2,
                       max_frag_charge=None):
    """b/y ions, ordinals 1..n-1, fragment charges 1..max(1, z_prec - 1) by default.
    Returns arrays (ion_type, ordinal, charge, mz)."""
    res = [AA_MASS[a] + mods.get(i, 0.0) for i, a in enumerate(peptide)]
    n = len(res)
    zmax = max_frag_charge or max(1, int(precursor_charge) - 1)
    types, ords, zs, mzs = [], [], [], []
    pre = np.cumsum([0.0] + res)
    for i in range(1, n):
        b = pre[i] + nterm
        y = pre[n] - pre[n - i] + H2O + cterm
        for t, neutral in (("b", b), ("y", y)):
            for z in range(1, zmax + 1):
                types.append(t); ords.append(i); zs.append(z)
                mzs.append((neutral + z * PROTON) / z)
    return np.array(types), np.array(ords), np.array(zs), np.array(mzs)


def match_ions(theo_mz, obs_mz, ppm=20.0, window=None, tol_da=None):
    """Nearest observed peak within tolerance for each theoretical m/z (peaks
    may be shared). Peaks and ions inside `window` (lo, hi) are excluded.

    tol_da sets an absolute tolerance in Da instead of ppm. Ion trap fragment
    error is roughly constant in Da, not in ppm, so a single ppm value is both
    too tight at low m/z and too loose at high m/z for that data.
    Returns a boolean array: matched."""
    mz = np.sort(np.asarray(obs_mz, dtype=float))
    if window:
        mz = mz[(mz < window[0]) | (mz > window[1])]
    matched = np.zeros(len(theo_mz), dtype=bool)
    if len(mz) == 0:
        return matched
    k = np.searchsorted(mz, theo_mz)
    lo = mz[np.clip(k - 1, 0, len(mz) - 1)]
    hi = mz[np.clip(k, 0, len(mz) - 1)]
    near = np.where(np.abs(lo - theo_mz) <= np.abs(hi - theo_mz), lo, hi)
    limit = tol_da if tol_da is not None else theo_mz * ppm / 1e6
    matched = np.abs(near - theo_mz) <= limit
    if window:
        matched &= ~((theo_mz >= window[0]) & (theo_mz <= window[1]))
    return matched


def _longest_run(ords, n):
    best = cur = 0
    for i in range(1, n):
        cur = cur + 1 if i in ords else 0
        best = max(best, cur)
    return best


def named_ion_errors(peptide, mods, nterm, cterm, charge, obs_mz, *, fixed=None, window=0.6):
    """{'b7': signed Da error, ...} for singly charged ions whose nearest peak
    is within +/-window. This is what lets a reader see consistency: six ions
    all within 0.02 Da of the arm's offset are real; nine scattered across
    the window are not, however consecutive they look."""
    mods = apply_fixed_mods(peptide, mods or {}, fixed or {})
    t, o, z, mz = theoretical_ladder(peptide, mods, nterm, cterm, int(charge))
    obs = np.sort(np.asarray(obs_mz, dtype=float))
    out = {}
    if not len(obs):
        return out
    for ti, oi, zi, m in zip(t, o, z, mz):
        if zi != 1:
            continue
        k = np.searchsorted(obs, m)
        lo, hi = obs[max(k - 1, 0)], obs[min(k, len(obs) - 1)]
        near = lo if abs(lo - m) <= abs(hi - m) else hi
        if abs(near - m) <= window:
            out[f"{ti}{int(oi)}"] = float(near - m)
    return out


def coverage(b_ords, y_ords, n, consec=5):
    """Coverage of cleavage sites 1..n-1. b_i covers site i, y_j covers n-j."""
    sites = n - 1
    b = {i for i in b_ords if 1 <= i <= sites}
    y = {j for j in y_ords if 1 <= j <= sites}
    union = b | {n - j for j in y}
    pct = (lambda k: round(100.0 * k / sites, 1)) if sites > 0 else (lambda k: 0.0)
    br, yr = _longest_run(b, n), _longest_run(y, n)
    return {"b_coverage_pct": pct(len(b)), "y_coverage_pct": pct(len(y)),
            "by_union_coverage_pct": pct(len(union)),
            "longest_b_run": br, "longest_y_run": yr, "longest_by_run": max(br, yr),
            "full_b": sites > 0 and len(b) == sites,
            "full_y": sites > 0 and len(y) == sites,
            "full_by_union": sites > 0 and len(union) == sites,
            f"consec{consec}": max(br, yr) >= consec,
            "n_ions_matched": len(b_ords) + len(y_ords),
            "b_ions": ";".join(f"b{i}" for i in sorted(b_ords)),
            "y_ions": ";".join(f"y{j}" for j in sorted(y_ords))}


def score_psm(peptide, mods, nterm, cterm, charge, obs_mz, *, ppm=20.0, window=None,
              consec=5, max_frag_charge=None, tol_da=None):
    t, o, z, mz = theoretical_ladder(peptide, mods, nterm, cterm, charge, max_frag_charge)
    m = match_ions(mz, obs_mz, ppm, window, tol_da)
    b = set(o[m & (t == "b")].tolist())
    y = set(o[m & (t == "y")].tolist())
    cov = coverage(b, y, len(peptide), consec)
    # signed error of each matched singly-charged ion: a tight cluster at the
    # instrument's offset is one real series; a scatter is chance matches
    errs = named_ion_errors(peptide, mods, nterm, cterm, charge, obs_mz)
    got = {f"{ti}{int(oi)}" for ti, oi, zi, ok in zip(t, o, z, m) if ok and zi == 1}
    e = {k: v for k, v in errs.items() if k in got}
    ev = np.array(list(e.values()))
    cov["ion_errors"] = ";".join(f"{k}:{v:+.3f}" for k, v in sorted(e.items(), key=lambda x: (x[0][0], int(x[0][1:]))))
    cov["ion_error_mad"] = float(np.median(np.abs(ev - np.median(ev)))) if len(ev) >= 3 else float("nan")
    cov["n_ions_matched"] = int(m.sum())
    cov["n_ions_theoretical"] = int(len(m))
    return cov


# ---------------------------------------------------------------- spectra
class SpectrumSource:
    """Look up MS2 peak lists by (file stem, scan) from mzML or MGF files."""

    def __init__(self, paths):
        self.paths = {}
        for p in paths:
            stem = re.sub(r"(\.gz)?$", "", p.name)
            stem = re.sub(r"\.(mzML|mzml|mgf|MGF)$", "", stem)
            self.paths[stem] = p
        self._open, self._index = {}, {}

    def _reader(self, stem):
        if stem not in self._open:
            if stem not in self.paths:
                raise KeyError(f"no spectrum file for {stem!r}; have {sorted(self.paths)[:5]}...")
            p = self.paths[stem]
            if p.name.lower().endswith((".mgf", ".mgf.gz")):
                from pyteomics import mgf
                r = mgf.IndexedMGF(str(p))
                idx = {}
                for i, s in enumerate(r):
                    pr = s["params"]
                    scan = pr.get("scans") or _scan_from_text(pr.get("title", ""))
                    if scan is not None:
                        idx[int(scan)] = i
                self._index[stem] = idx
            elif _has_index(p) and not p.name.endswith(".gz"):
                r = _FastMzML(p)           # ~1 ms per spectrum vs ~150 ms through pyteomics
                self._index[stem] = r.scan_index
            else:
                from pyteomics import mzml
                r = mzml.MzML(str(p), use_index=True)
                idx = {}
                for i, sid in enumerate(r.index["spectrum"].keys()):
                    sc = _scan_from_text(sid)
                    idx[sc if sc is not None else i + 1] = sid
                self._index[stem] = idx
            self._open[stem] = r
        return self._open[stem], self._index[stem]

    def get(self, stem, scan):
        r, idx = self._reader(stem)
        key = idx.get(int(scan))
        if key is None:
            return None
        if isinstance(r, _FastMzML):
            return r.mz(key)
        s = r[key] if isinstance(key, int) else r.get_by_id(key)
        return np.asarray(s["m/z array"], dtype=float)


class _FastMzML:
    """Indexed mzML: seek to a spectrum by the file's own offset index and decode
    its m/z array directly. Falls back to pyteomics for encodings it does not
    handle (e.g. numpress)."""
    _NS = "{http://psi.hupo.org/ms/mzml}"

    def __init__(self, path):
        self.path = path
        self.fh = open(path, "rb")
        self.fh.seek(-4096, 2)
        tail = self.fh.read().decode("utf-8", "replace")
        off = int(re.search(r"<indexListOffset>(\d+)</indexListOffset>", tail).group(1))
        self.fh.seek(off)
        index_xml = self.fh.read().decode("utf-8", "replace")
        spec = re.search(r'<index name="spectrum">(.*?)</index>', index_xml, re.S).group(1)
        self.offsets = {}
        self.scan_index = {}
        for i, (sid, o) in enumerate(re.findall(r'<offset idRef="([^"]+)"[^>]*>(\d+)</offset>', spec)):
            self.offsets[sid] = int(o)
            sc = _scan_from_text(sid)
            self.scan_index[sc if sc is not None else i + 1] = sid
        self._fallback = None

    def _element(self, sid):
        import xml.etree.ElementTree as ET
        self.fh.seek(self.offsets[sid])
        buf = b""
        while b"</spectrum>" not in buf:
            chunk = self.fh.read(1 << 16)
            if not chunk:
                break
            buf += chunk
        xml = buf[:buf.index(b"</spectrum>") + len(b"</spectrum>")]
        xml = xml.replace(b"<spectrum ", b'<spectrum xmlns="http://psi.hupo.org/ms/mzml" ', 1)
        return ET.fromstring(xml)

    def mz(self, sid):
        import base64
        import zlib
        el = self._element(sid)
        ns = self._NS
        for arr in el.iter(f"{ns}binaryDataArray"):
            acc = {c.get("accession") for c in arr.iter(f"{ns}cvParam")}
            if "MS:1000514" not in acc:              # m/z array
                continue
            if acc & {"MS:1002312", "MS:1002313", "MS:1002314", "MS:1002746", "MS:1002747", "MS:1002748"}:
                break                                 # numpress: use pyteomics
            raw = base64.b64decode(arr.find(f"{ns}binary").text or "")
            if "MS:1000574" in acc:                   # zlib
                raw = zlib.decompress(raw)
            dtype = "<f8" if "MS:1000523" in acc else "<f4"
            return np.frombuffer(raw, dtype=dtype).astype(float)
        if self._fallback is None:
            from pyteomics import mzml
            self._fallback = mzml.PreIndexedMzML(str(self.path))
        return np.asarray(self._fallback.get_by_id(sid)["m/z array"], dtype=float)


def _scan_from_text(t):
    m = re.search(r"scan=(\d+)", str(t)) or re.search(r"\.(\d+)\.\1\.\d+$", str(t))
    return int(m.group(1)) if m else None


def _has_index(p):
    try:
        with open(p, "rb") as fh:
            fh.seek(-2048, 2)
            return b"indexListOffset" in fh.read()
    except OSError:
        return False


# ---------------------------------------------------------------- PSM tables
PRESETS = {
    # FragPipe psm.tsv. Spectrum = '<file>.<scan>.<scan>.<z>'.
    "fragpipe": dict(peptide="Peptide", charge="Charge", score="Hyperscore", higher_better=True,
                     spectrum="Spectrum", mods="Assigned Modifications", mods_format="fragpipe"),
    # Generic: one row per PSM with explicit file/scan and a modified sequence.
    "generic": dict(peptide="peptide", charge="charge", score="score", higher_better=True,
                    file="spectrum_file", scan="scan", modseq="modified_sequence",
                    mods_format="delta"),
}


def normalize_psms(df, preset="generic", **override):
    """Return columns: peptide, charge, score, file, scan, mods, nterm, cterm, form."""
    override = {k: v for k, v in override.items() if v is not None}
    c = {**PRESETS[preset], **override}
    out = pd.DataFrame(index=df.index)
    if "spectrum" in c and c.get("spectrum") in df.columns and "file" not in override:
        parts = df[c["spectrum"]].astype(str).str.rsplit(".", n=3, expand=True)
        out["file"], out["scan"] = parts[0], parts[1].astype(int)
    else:
        out["file"] = df[c["file"]].astype(str).map(lambda s: re.sub(r"\.(mzML|mgf|raw|d)$", "", s, flags=re.I))
        out["scan"] = df[c["scan"]].astype(int)
    out["charge"] = df[c["charge"]].astype(int)
    out["score"] = df[c["score"]].astype(float) * (1 if c.get("higher_better", True) else -1)
    fmt = c["mods_format"]
    peps, mods, nts, cts = [], [], [], []
    if fmt == "fragpipe":
        for p, s in zip(df[c["peptide"]].astype(str), df[c["mods"]]):
            m, nt, ct = parse_fragpipe_mods(s, p)
            peps.append(p); mods.append(m); nts.append(nt); cts.append(ct)
    else:
        for s in df[c["modseq"]]:
            p, m, nt, ct = parse_modified_sequence(s, fmt)
            peps.append(p); mods.append(m); nts.append(nt); cts.append(ct)
    out["peptide"], out["mods"], out["nterm"], out["cterm"] = peps, mods, nts, cts
    out["form"] = [f"{p}|{sorted(m.items())}|{nt:.3f}|{ct:.3f}|{z}"
                   for p, m, nt, ct, z in zip(peps, mods, nts, cts, out["charge"])]
    return out


def select_candidates(psms, max_candidates=5, lock_to_top=True):
    """Per peptide: top PSMs by score. lock_to_top keeps only PSMs sharing the
    top PSM's charge and modified form (the atlas rule)."""
    psms = psms.sort_values("score", ascending=False, kind="stable")
    keep = []
    for _, g in psms.groupby("peptide", sort=False):
        if lock_to_top:
            g = g[g.form == g.form.iloc[0]]
        keep.append(g.head(max_candidates))
    out = pd.concat(keep) if keep else psms.iloc[:0]
    out["candidate_rank"] = out.groupby("peptide").cumcount() + 1
    return out


def score_candidates(cands, spectra, *, fixed=None, ppm=20.0, window=None, consec=5, tol_da=None,
                     max_frag_charge=None, log=print):
    rows = []
    fixed = fixed or {}
    missing = 0
    for n, r in enumerate(cands.itertuples(index=False)):
        mz = spectra.get(r.file, r.scan)
        if mz is None:
            missing += 1
            continue
        mods = apply_fixed_mods(r.peptide, r.mods, fixed)
        cov = score_psm(r.peptide, mods, r.nterm, r.cterm, r.charge, mz, ppm=ppm, window=window,
                        tol_da=tol_da,
                        consec=consec, max_frag_charge=max_frag_charge)
        rows.append({"peptide": r.peptide, "candidate_rank": r.candidate_rank, "file": r.file,
                     "scan": r.scan, "charge": r.charge, **cov})
        if n and n % 5000 == 0:
            log(f"  scored {n}/{len(cands)} PSMs")
    if missing:
        log(f"  {missing} PSMs had no spectrum in the given files (skipped)")
    return pd.DataFrame(rows)


BEST_COLS = ["file", "scan", "charge", "b_ions", "y_ions", "ion_errors", "ion_error_mad"]


def best_per_peptide(scored, consec=5):
    """Each criterion maximized independently over a peptide's candidates,
    plus WHICH ions the best-covered candidate matched (best_*), so a
    reader can see the ladder rather than only its score."""
    if scored.empty:
        return scored
    agg = scored.groupby("peptide").agg(
        n_candidates=("candidate_rank", "size"),
        b_coverage_pct=("b_coverage_pct", "max"),
        y_coverage_pct=("y_coverage_pct", "max"),
        by_union_coverage_pct=("by_union_coverage_pct", "max"),
        longest_by_run=("longest_by_run", "max"),
        full_b=("full_b", "any"), full_y=("full_y", "any"),
        full_by_union=("full_by_union", "any"),
        **{f"consec{consec}": (f"consec{consec}", "any")},
    ).reset_index()
    have = [c for c in BEST_COLS if c in scored.columns]
    order = [c for c in ("by_union_coverage_pct", "longest_by_run", "n_ions_matched")
             if c in scored.columns]
    best = (scored.sort_values(order, ascending=False)
            .drop_duplicates("peptide")[["peptide"] + have]
            .rename(columns={c: f"best_{c}" for c in have}))
    return agg.merge(best, on="peptide", how="left")


def rollup_proteins(query, per_peptide, consec=5):
    """Protein passes a criterion if any of its peptides does. Peptides with no
    scored PSM count as not passing."""
    pp = per_peptide.set_index("peptide") if not per_peptide.empty else None
    crit = ["full_b", "full_y", "full_by_union", f"consec{consec}"]
    rows = []
    for r in query.itertuples(index=False):
        d = {"protein_id": r.protein_id, "n_peptides_scored": 0}
        for c in crit:
            d[f"any_{c}"] = False
        d["max_by_union_coverage_pct"] = np.nan
        d["max_longest_by_run"] = np.nan
        d[f"n_peptides_consec{consec}"] = 0
        if pp is not None:
            hit = pp.reindex([p for p in r.peptides if p in pp.index])
            if len(hit):
                d["n_peptides_scored"] = len(hit)
                for c in crit:
                    d[f"any_{c}"] = bool(hit[c].any())
                d["max_by_union_coverage_pct"] = hit.by_union_coverage_pct.max()
                d["max_longest_by_run"] = hit.longest_by_run.max()
                d[f"n_peptides_consec{consec}"] = int(hit[f"consec{consec}"].sum())
                # the ions behind the best number, so the number can be checked
                top = hit.sort_values(["by_union_coverage_pct", "longest_by_run"],
                                      ascending=False).iloc[0]
                d["best_peptide"] = top.name
                for c in BEST_COLS:
                    if f"best_{c}" in hit.columns:
                        d[f"best_{c}"] = top[f"best_{c}"]
        rows.append(d)
    return pd.DataFrame(rows)


def parse_fixed(items):
    """['C=57.02146', 'K=tmt'] -> {'C': 57.02146, 'K': 229.16293}"""
    out = {}
    for it in items or []:
        a, v = it.split("=")
        out[a.strip().upper()] = LABEL_MASS[v.lower()] if v.lower() in LABEL_MASS else float(v)
    return out
