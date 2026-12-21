# peptide-tape

Peptide-evidence filters for proteogenomic identifications of novel ORFs and
microproteins. It asks four questions of every protein a search credits with
peptides, and measures the tolerances those questions depend on:

| Command | Question | Main output columns |
| --- | --- | --- |
| `count` | How many distinct peptides support it? | `n_peptides`, `n_sites`, `ge2_peptides` ... |
| `ladder` | Does at least one PSM show a convincing b/y fragment-ion ladder? | `any_consec5`, `any_full_by_union`, `any_full_b`, `any_full_y` |
| `specificity` | Could another protein in the reference proteome explain the same peptides? | `specificity` (Unique / Shared peptide / Possible fragment · same gene / · other protein / Same-mass peptide elsewhere / Deamidation-only match) |
| `cds-overlap` | Do the peptides sit on nucleotides that already encode an annotated CDS? | `status` (All / Some / No peptides) |
| `discriminate` | For an ambiguous peptide, which b/y ions separate it from its twin, and were they observed? | `n_discriminating`, `discriminating_ions`, `observed_discriminating_ions`, `discrimination_verdict` |
| `calibrate` | What are this instrument's fragment errors, and which tolerance and verification window do they justify? | `centre_da`, `mad_da`, `shape` (da / ppm), decoy sweep, near-cognate chance by length |
| `rollup` | Join the per-protein tables into one, one row per protein. | |

These are the four filter groups of the Brain Microprotein Atlas dashboard
(Peptide Evidence, Fragment-Ion Coverage, Peptide Specificity, Peptides on
Annotated CDS), extracted from the atlas code
([brain-microprotein-atlas](https://github.com/brendan-miller-salk/brain-microprotein-atlas))
so that they run on any search engine's output, any reference proteome and any
genome annotation.

## Install

```bash
git clone https://github.com/brendan-miller-salk/peptide-tape && cd peptide-tape
pip install -e .              # count, specificity, cds-overlap, rollup (pandas, numpy)
pip install -e ".[spectra]"   # + ladder (pyteomics, psims, lxml for mzML/MGF)
pip install -e ".[test]"      # + pytest
```

Python 3.9 or later.

## Input contract

Every command reads the same **query table**: the proteins under evaluation and
their detected peptides. Either form works:

- **Wide**: one row per protein, all peptides in one cell. The cell can be a list
  literal (`['AAK', 'LLR']`) or delimited by `;`, `,` or `|`.
- **Long** (`--long`): one row per protein-peptide pair. A search engine's
  peptide or PSM report can be used directly.

Column names are options: `--protein-col`, `--peptide-col`, `--sequence-col`,
`--gene-col`. Peptides are stripped of modifications and flanking residues. Use
`--filter` to subset rows with a pandas query, for example
`"Database != 'Swiss-Prot'"` or `"Probability >= 0.99"`.

| Command | Also needs |
| --- | --- |
| `count` | nothing |
| `ladder` | PSM table(s) and the spectra (mzML or MGF) |
| `specificity` | protein sequences (column or `--proteins-fasta`); reference FASTA(s) |
| `cds-overlap` | protein sequences; ORF CDS models (GTF or BED12); annotation GTF |
| `discriminate` | the `specificity` output; PSM table(s) and the spectra |
| `calibrate` | PSM table(s) and the spectra; optionally a reference FASTA |

Apply FDR and PSM gates before or through `--filter`. The package does not re-score identifications.

## Quick start

`bash examples/run_example.sh` builds a three-protein synthetic dataset and runs
every command on it in a few seconds. Each example protein lands on a different
verdict.

FragPipe output, label-free, GENCODE annotation:

```bash
Q="--query peptide_table.csv --protein-col protein_id --peptide-col peptides --gene-col gene_name"

peptape count       $Q --out out/counts.csv

peptape ladder      $Q --psms fragpipe/psm.tsv --preset fragpipe \
                        --spectra mzml/ --label none --outdir out/ladder

peptape specificity $Q --reference UP000005640_with_isoforms.fasta.gz \
                        --processes 8 --out out/specificity.csv

peptape cds-overlap $Q --orf-gtf my_orfs.gtf --annotation-gtf gencode.v47.annotation.gtf \
                        --exclude-source MyORFCaller --out out/cds_overlap.csv \
                        --bed-out out/peptides.bed

peptape rollup --counts out/counts.csv --ladder out/ladder/ladder_proteins.csv \
                   --specificity out/specificity.csv --cds-overlap out/cds_overlap.csv \
                   --out out/peptide_evidence.csv
```

`peptape <command> --help` lists every option. Defaults that matter are covered below.

## What each filter does

### count

`n_peptides` counts distinct peptide sequences, as the atlas did. Missed-cleavage
variants, Met± forms and nested peptides each count separately. `n_sites`
collapses those to non-overlapping locations, which is the stricter count. Tier
flags `ge{N}_peptides` and `ge{N}_sites` are written for each N in `--tiers`
(default 2 3 4).

### ladder

For each PSM, the command builds the theoretical b/y ladder of the modified
peptide: ordinals 1 to n−1, fragment charges 1 to max(1, z−1). Each ion is
matched to the nearest observed peak within `--ppm` (default 20), and peaks may
be shared. Peaks and ions inside the reporter-ion window (`--label tmt|tmtpro|itraq4|itraq8`
or `--reporter-window LO HI`) are excluded. The coverage criteria are:

- `full_b`, `full_y`: every b, or every y, ordinal is matched.
- `full_by_union`: every cleavage site is covered by a b or a y ion.
- `consec5`: a run of ≥5 consecutive b ions or ≥5 consecutive y ions. b and y
  runs are not joined. `--consec` changes the run length.

Candidates per peptide are the top `--max-candidates` PSMs by score (default 5).
By default they are restricted to the top PSM's charge and modified form
(`--no-lock` turns this off). Each criterion takes its best value over the
candidates independently, so `full_b` and `full_y` can come from different PSMs.
A protein passes a criterion if any of its peptides does. Outputs are
`ladder_candidates.csv`, `ladder_peptides.csv` and `ladder_proteins.csv`.

PSM formats:

- `--preset fragpipe` reads `psm.tsv` directly: `Spectrum`, `Peptide`, `Charge`,
  `Hyperscore`, `Assigned Modifications`.
- `--preset generic` reads any table with `spectrum_file`, `scan`, `charge`,
  `score`, and a `modified_sequence` holding bracketed mass deltas
  (`n[229.16]PEPM[15.99]K`). Use `--mods-format total` if the brackets hold
  total residue masses. Every column name can be overridden (`--psm-*-col`). Use
  `--lower-score-better` for q-values or PEP.
- Fixed modifications missing from the PSM table are added with `--fixed-mod`
  (default `C=57.02146`, plus `K=tmt` etc. for labelled data).

Each scored PSM (`ladder_candidates.csv`) also records **which** ions matched and how far off each sat: `b_ions`, `y_ions`, `ion_errors` (`b2:+0.188;b3:+0.143;…`) and `ion_error_mad`. The per-peptide and per-protein tables carry them forward as `best_*` for the best-covered PSM, with `best_peptide`, `best_file` and `best_scan` naming it, so a coverage number can be checked against the ions behind it. Read `ion_error_mad` next to `calibrate`'s `mad_da` for the arm: a matched set whose spread is at or below the instrument's is one real series; a wider scatter is chance peaks that happened to fall in the window.

### specificity

Each peptide is searched, with I = L, against every reference sequence except
those identical to the query protein. The first hit wins, in this order:

1. identical: `identical_except_IL` if the match holds only via I/L.
2. same-mass rearranged: one 1- or 2-residue unit swapped for another unit
   with the same elemental composition (full list below).
3. deamidation: a single N→D or Q→E.

**Same-mass rearrangements searched** (default `--max-unit 2`). A variant
differs from the query by exactly one swap at one position; the reference is
then searched for that variant. Units with the same composition:

- **Any two adjacent residues in reverse order**, XY↔YX (e.g. FP↔PF). This
  covers all 171 pairs of the 19 residues (I is folded into L).
- **Different residues with the same composition.** These 15 groups are every
  case among 1- and 2-residue units:

| Monoisotopic mass (Da) | Composition | Interchangeable units |
| --- | --- | --- |
| 114.04293 | C4H6N2O2 | N, GG |
| 128.05858 | C5H8N2O2 | Q, AG, GA |
| 158.06914 | C6H10N2O3 | AS, SA, GT, TG |
| 170.10552 | C8H14N2O2 | AV, VA, GL, LG |
| 185.08004 | C7H11N3O3 | AN, NA, GQ, QG |
| 186.06405 | C7H10N2O4 | AD, DA, EG, GE |
| 200.11609 | C9H16N2O3 | LS, SL, TV, VT |
| 202.07760 | C8H14N2O2S | AM, MA, CV, VC |
| 215.09061 | C8H13N3O4 | NT, TN, QS, SQ |
| 216.07462 | C8H12N2O5 | DT, TD, ES, SE |
| 227.12699 | C10H17N3O3 | LN, NL, QV, VQ |
| 228.11100 | C10H16N2O4 | DL, LD, EV, VE |
| 234.10044 | C12H14N2O3 | AY, YA, FS, SF |
| 243.08552 | C9H13N3O5 | DQ, QD, EN, NE |
| 300.12224 | C15H16N4O3 | HY, YH, NW, WN |

Compositions are for unmodified residues. With carbamidomethylated
cysteine, AM↔CV is still reported but the two are 57 Da apart in the
spectrum. Not searched:

- near-isobaric pairs such as K/Q (0.036 Da) or F/oxidised M (0.033 Da);
- more than one swap in the same peptide;
- rearrangements of 3 or more residues, unless you raise `--max-unit`, which
  multiplies the variants per peptide.

For a same-mass hit, `n_fragment_ions_that_distinguish` counts the b/y ions
whose mass differs by more than `--ion-tol` between the two peptides. A value
of 0 means no spectrum can tell them apart.

The enzyme status of the matching stretch in the reference protein then decides
between two verdicts:

- **Shared peptide**: the enzyme releases it from that protein too.
- **Possible fragment**: it needs a non-enzymatic cut, so a strictly enzymatic
  search credited it to the query, whose own start or stop supplied the cut.

A fragment is "same gene" when a matching protein carries the query's
`--gene-col` value. Gene names come from the FASTA header via `--gene-regex`,
which defaults to UniProt's `GN=`.

Use the reference the search used, plus anything else that could explain the
spectra. Pass several FASTAs to include contaminants or the other novel ORFs.
"Ambiguous" means unsupported by peptide specificity alone, not disproved.
The test is theoretical, not spectral. A semi-specific re-search is the
experimental test.

Settings and their defaults:

| Setting | Default | Atlas (`--legacy`) |
| --- | --- | --- |
| Enzyme | `--cleave-after KR`, no proline rule (`--not-before P` to add it) | same |
| Initiator-Met clip: residue 2 after Met1 counts as an enzymatic N-terminus | on (`--no-met-clip`) | off. The atlas search clipped Met, the atlas flags did not |
| Same-gene decided on | all matching genes (`--gene-cap N`) | first 8 alphabetically |
| Distinguishing-ion tolerance | 0.005 Da | same |

Runtime is about 0.8 s per protein with peptides, per process, against UniProt
human with isoforms (250k distinct sequences). With `--processes 8`, 3,200
proteins take about 8 minutes.

### discriminate

`specificity` reports how many fragment ions *could* separate a peptide from the protein that might explain it; `ladder` reports how much of the b/y ladder was *observed*. Neither says whether the ions that matter are among the ones seen, so an ambiguous call still had to be settled by opening the spectrum. This joins them.

For each entry `specificity` did not call `Unique`, it recomputes the singly-charged b/y ladder of the peptide and of its twin, takes the ions whose m/z differs by more than `--ion-tol` (0.005 Da), and intersects those with the ions matched in that peptide's own PSMs:

| `discrimination_verdict` | meaning |
| --- | --- |
| `resolved` | every distinguishing ion was observed, at tight tolerance |
| `partly resolved` | some were. One ion inside tolerance can be noise, so this is evidence, not proof |
| `not resolved` | none were: the spectrum does not choose between the two |
| `indistinguishable` | no b/y ion differs at all, so no spectrum ever can |
| `no spectrum scored` | no PSM for that peptide in the given tables |

**High ladder coverage does not imply resolution.** A peptide can cover 92% of its ladder and still be unresolved when the one ion that differs is the one not seen; a letter-identical twin has no distinguishing ion at any coverage. Conversely a 2-ion difference fully observed settles the question, however sparse the rest of the ladder.

`discriminating_ion_errors` lists the signed error of every observed distinguishing ion, `discriminating_ion_mad` their spread, and `verify_windows` the measured window each group's ions were judged against. These are the columns that separate a real series from an imitation: six ions within 0.02 Da of the arm's offset are real; nine scattered across the window are not, however consecutive they look.

`n_discriminating` reproduces `specificity`'s own `n_fragment_ions_that_distinguish` — a unit test asserts the two agree — and adds which ions they are.

#### Tolerance: ion trap error is constant in Da, not ppm

Use `--ppm-by KEY=PPM --ppm-by-col COLUMN` when runs differ in mass accuracy. Matching ion trap spectra at an Orbitrap tolerance silently reports zero observed ions — not an error, just an empty result.

A ppm tolerance is the wrong instrument for ion trap data. Measured on one Orbitrap/ion-trap dataset from confident ion–peak pairs:

| Arm | Error | Shape |
| --- | --- | --- |
| HCD (Orbitrap) | median −2.0 ppm, quartiles −9 to +5.5 | ~0.003 Da flat; **20 ppm is right** |
| CID (ion trap) | median **+0.118 Da, constant across every mass bin** | 331 ppm at *m/z* 300, 60 ppm at 1500 |

Because the CID error is flat in Da, no single ppm value fits: anything loose enough for low *m/z* is far too loose up top. Use `--tol-da-by KEY=DA` instead, which takes precedence over ppm for that key:

```
peptape discriminate ... --ppm-by hcd=20 --tol-da-by cid=0.3 --ppm-by-col arm
```

`--tol-da` sets it for every arm. On that dataset ±0.3 Da covers 93.8% of observed error. 87% of the CID errors were positive, i.e. a systematic calibration offset; peptape reports rather than silently corrects it, since correcting a miscalibration you have not verified is how a tool starts inventing matches.

Pick the tolerance from your own data, and note the cost: against an 890-peak CID spectrum the random-match rate was 2.0% at 20 ppm but 40.5% at ±0.3 Da. Ion counts from a loose tolerance corroborate; they do not prove.

#### An ion counts when it sits where real ions sit

A loose window sweeps up unrelated peaks, so every matched ion is checked against the window real ions actually occupy. That window is **measured, not assumed**, because ion trap error is not centred on zero: `--tight-mads` (default 2) sets its half-width in MADs of the error distribution, and both the centre and the MAD are pooled per `--ppm-by-col` group from the ions matched in that group.

A fixed tight window centred on zero is the wrong test — on one dataset ±0.05 Da kept only 42% of real CID ions, so it measured calibration rather than reality. Pooling matters too: estimated from a single 6-ion spectrum the centre wobbles by ±0.042 Da and keeps 65% of real ions, against 80% at 40.

The default of 2 MAD comes from a shifted-ladder decoy control (every b/y ion moved 11.5 Da, a mass no fragment has): decoy contamination is 4.9% at 2 MAD, 8.2% at 3, 13.2% at 4. Measured windows on that dataset were CID +0.1175 ± 0.1265 Da (481 ions) and HCD −0.0007 ± 0.0063 Da (225 ions), logged on every run.

Consistency, not count, is what separates signal from noise. One pseudogene peptide showed **nine consecutive b ions (b7–b15)**, each spanning the single substitution dividing it from β-actin — the shape of a textbook ion series — but they scattered from +0.097 to +0.243 Da, and its own HCD spectrum showed 0 of 21. A 7-mer's six ions clustered within 0.02 Da of the arm's offset and are real.

A verdict of `not resolved` says so explicitly when this happens:

```
not resolved: 0/21 at tight tolerance (9 seen only at the loose tolerance)
partly resolved: 2/24 distinguishing ions observed, +9 loose-only
```

#### Near-cognates: what `Unique` does not cover

`specificity` only searches exact-composition variants — I/L, same-mass swaps, deamidation. A plain substitution changes the peptide's mass, so it never appears there and the entry is called `Unique`. For a pseudogene of an abundant parent that is the wrong blind spot: ACTBP11's `HQGVMVSMGQKDSYVGDEAQSKR` differs from β-actin by one S→G, 30 Da, invisible to a same-mass test.

`--reference FASTA [FASTA ...]` searches the full reference for stretches within `--max-subs` substitutions (default 1) and feeds any it finds through the same ion test. `--reference` implies `--include-unique`, which on its own re-examines `Unique` entries against their specificity twins.

Two guards keep this honest:

- **A length floor** (`MIN_NEAR_COGNATE_LEN`, 9 aa). Against a 294k-sequence human reference with random tryptic decoys, a 7-mer finds a 1-substitution neighbour **70%** of the time and an 8-mer 15%, while nothing of length ≥9 did (0/40 at each of 9, 11, 14, 16, 22, 23, 27). Below the floor a hit is noise, so those peptides are skipped and the count is logged.
- **Self-matches are dropped.** A peptide finds its own entry at 0 substitutions; `specificity` already covers exact sharing.

The search scans the reference once for all peptides, with a pigeonhole prefilter: with ≤ *k* substitutions, a peptide split into *k*+1 chunks must match one chunk exactly, so only sequences containing some chunk need the full comparison. On 92 peptides against 294k sequences this ran in ~42 s rather than ~70 min.

**A near-cognate hit is not a refutation.** It means a competitor exists that a same-mass search could not see; the ion test then says whether the spectra rule it out. When they do not, the entry is *unresolved, not rejected* — usually because the distinguishing ions were never acquired, which is a statement about coverage.

### calibrate

Every tolerance the other commands use can be read off this instead of assumed. From PSMs and spectra it measures, per `--group-col` (the same column `discriminate --ppm-by-col` uses, e.g. an acquisition-mode column):

1. **Shape.** Error by m/z bin in both Da and ppm. An Orbitrap's error is flat in ppm; an ion trap's is flat in Da, so its ppm error shrinks with m/z. Whichever unit is flatter is the right one for a tolerance, and the recommendation says `--ppm-by` or `--tol-da-by` accordingly.
2. **Centre and spread.** Median and MAD of the error. Ion trap error is offset from zero; the offset is what makes a tight window centred on zero the wrong test.
3. **Decoy control.** The whole ladder is moved by `--decoy-shift` (11.5 Da, a mass no fragment differs by) and scored identically. `calibration_sweep.csv` reports real and decoy ions kept at 1–6 MAD around the centre and at fixed Da and ppm windows around zero. The ratio is the contamination a window admits.
4. **Near-cognate chance.** With `--reference`, how often a random tryptic peptide of each length finds a ≤ `--max-subs` neighbour, which is the floor below which `discriminate --reference` says nothing.

On the Orbitrap / ion-trap dataset that set the defaults:

```
[cid] 481 ions: centre +0.1175 Da, MAD 0.0632 Da, 87% positive
  error is flat in Da (ion trap shape): score with --tol-da-by cid=0.35
  verification window: +0.1175 +/- 0.1265 Da (2 MAD), admits 4.8% decoy, keeps 78% of real ions
[hcd] 225 ions: centre -0.0007 Da, MAD 0.0032 Da, 40% positive
  error is flat in ppm (Orbitrap shape): score with --ppm-by hcd=20
  verification window: -0.0007 +/- 0.0063 Da (2 MAD), admits 0.6% decoy, keeps 72% of real ions
```

The sweep is where the defaults come from. For CID, decoy contamination at 1–6 MAD runs 3.3, **4.8**, 8.8, 13.7, 22.5, 35.4%: 2 MAD is the knee, hence `TIGHT_MADS = 2`. The fixed windows show the two traps in one table: a zero-centred ±0.05 Da keeps 16% of real CID ions, and 20 ppm keeps 4% while admitting 39% decoy, which is why an ion-trap arm scored at an Orbitrap tolerance comes back empty. The near-cognate chance by length was 62.5% at 7 aa, 10% at 8, 2.5% at 9 and 0 at 10 and above, hence `MIN_NEAR_COGNATE_LEN = 9`.

Run it on your own data before trusting those two numbers; they are properties of one instrument pair.

### cds-overlap

1. Each peptide is found in its ORF's protein sequence and mapped to genomic
   blocks along the ORF's spliced CDS (`--orf-gtf`, matched on `--orf-id-attr`,
   default `transcript_id`; or `--orf-bed`, BED12 with thick = CDS). Proteins with
   no ORF model, or whose CDS length is not 3 × protein length (+3 when the stop
   is included), get status `Not placed`.
2. Annotated CDS come from `--annotation-gtf`. Records from your own ORF caller
   are dropped with `--exclude-source`, and records whose id equals a query id
   are dropped automatically. The rest are merged per chromosome and strand.
3. A peptide overlaps when at least `--min-overlap-nt` (default 1) of its
   nucleotides fall in that CDS, on the same strand (`--strand both` to include
   the other), in any frame.

Expect overlap for in-frame isoforms and internal ORFs. Upstream and downstream
ORFs that sit clear of the main CDS should not overlap, which makes a useful
sanity check. `--bed-out` writes the placed peptides as BED12 for a genome
browser.

## Validation

`pytest tests/` runs 21 tests on synthetic inputs, plus a check of the ladder
against the atlas's own functions when the atlas repo sits next to this folder
(`ATLAS=../Github`).

`tests/reproduce_atlas.py` reruns two filters on atlas data and compares the
results with the tables the atlas ships:

| Check | Result |
| --- | --- |
| `cds` with atlas inputs (pre-placed peptide BED + per-smORF CDS table) | 2,668 / 2,668 smORFs identical |
| `cds` generic path: peptide placement from the ORF GTF | 3,268 / 3,268 peptides on identical genomic blocks |
| `cds` generic path: overlap against the combined annotation GTF | 2,668 / 2,668 verdicts identical |
| `ladder` vs atlas `theoretical_by_ladder` / `match_ladder` / `coverage_stats` | 300 / 300 random PSMs identical on every criterion and ion count |
| `specificity --legacy` vs shipped flags, current UniProt (286k entries vs the atlas's 169,651) | 4,707 / 4,814 identical. All 107 differences go the way a larger reference should push them (74 unique→matched, 16 fragment→shared, 13 same-mass→identical); none ambiguous→unique |
| `ladder` end-to-end on a real FragPipe run (label-free, Orbitrap Eclipse, 4 mzML, 7,426 PSMs) | runs in 1.6 s; 126 peptides, 88 proteins; mzML reader returns arrays identical to pyteomics |

`count` matches the atlas by construction: it counts distinct sequences per
protein.

## Known limitations and open items

- **ladder** has no PROSIT step. The atlas used PROSIT spectral angle to pick a
  representative PSM and to grade spectra. This package scores every candidate
  PSM on the ladder alone, which matches the atlas dashboard's "best candidate
  per criterion" rollup. Spectral-angle grading would be a separate add-on
  (Koina API).
- **ladder** ignores neutral losses, isotope peaks and internal ions, as the atlas did.
- **ladder** reads mzML and MGF. Scans are found from `scan=N` in the native ID
  or the MGF `SCANS`/`TITLE`. Other vendors' ID schemes may need a small adapter
  in `SpectrumSource`.
- **specificity** results depend on the reference release. Record the release
  (UniProt release number or download date) with every run.
- **specificity** only tests exact-composition swaps. Near-isobaric pairs such
  as K/Q (0.036 Da) are not considered. Raise `--max-unit` for longer swap units.
- **cds-overlap** is frame-agnostic: it reports nucleotide overlap, not whether
  the peptide is read in the annotated frame.
- **cds-overlap**: an ORF whose own CDS is in the annotation GTF under a
  different id from its query `protein_id` will overlap itself. Exclude it by
  source or id.

## Layout

```
peptape/
  io.py           query table, FASTA, peptide parsing
  count.py        peptide evidence
  ladder.py       fragment-ion ladder, PSM normalization, mzML/MGF lookup
  specificity.py  reference search, verdicts, twin peptides
  cds_overlap.py  peptide placement, annotated-CDS overlap, BED12 export
  discriminate.py distinguishing ions vs observed ions for ambiguous entries
  calibrate.py    fragment error shape, centre, spread; decoy sweep; near-cognate chance
  rollup.py       join per-protein tables
  cli.py          command line
tests/
  test_units.py            synthetic unit tests
  test_ladder_vs_atlas.py  ladder vs the atlas implementation
  reproduce_atlas.py       regression against shipped atlas tables
```

## Provenance

The code is ported from the atlas repo,
[brain-microprotein-atlas](https://github.com/brendan-miller-salk/brain-microprotein-atlas):

| Package module | Atlas source |
| --- | --- |
| `specificity.py` | `Code/Peptide_specificity/make_peptide_flags.py` + `add_twin_peptides.py` |
| `cds_overlap.py` | `Code/Peptide_specificity/peptide_cds_overlap.py`, plus `read_annotated_cds` in `Code/RP3_analysis/smorf_flank_psites.py` |
| `ladder.py` | `theoretical_by_ladder`, `match_ladder` and `coverage_stats` in `Code/Peptide_TMT_analysis/prosit/prosit_pipeline.py`; rollup from `Results/microproteins_dashboard.py` |
| `count.py` | `_count_peptides` in `Results/microproteins_dashboard.py` |

Peptide placement in `cds_overlap.py` is new. The script that produced the
atlas's `smorf_psm_genomic.bed` is not in that repo; this code reproduces it.

## License

MIT; see `LICENSE`.
