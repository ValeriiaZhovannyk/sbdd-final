# SBDD final project — context for Claude Code

## What this project is

A structure-based drug design pipeline run end to end against an understudied
human kinase that has no experimental structure. Course: Structure-Based Drug
Design (KSE). **The deliverable is the POSTER, and only the poster.** Course
Report topic #2 ("Docking vs. Co-folding") was submitted long ago and is closed
— do not treat it as pending work or as a reason to do anything. Its methods and
framing are a useful *source* to reuse here, nothing more. When deciding what to
do next, ask what the poster needs.

Pipeline:

1. Target selection from Pharos (IDG / Illuminating the Druggable Genome).
2. AlphaFold3 structure prediction, co-folded with ATP + Mg2+.
3. Pocket detection — P2Rank CLI + fpocket, not the PrankWeb web server
   (same engine as P2Rank; see "Pocket detection").
4. Enamine ligand subset chosen to fit the pocket.
5. Virtual screen with AutoDock Vina.
6. Focused re-dock of the hits at higher exhaustiveness.
7. Affinity characterisation with PRODIGY-LIG (not plain PRODIGY — that one is
   for protein-protein complexes).

## Current scope (changed 2026-12-05)

**Restarting target selection with ALL Tdark/Tbio kinases from Pharos**, not the
earlier narrower slice. Previous rounds used extra filters (PANTHER class
kinase + IDG family Enzyme; then DTO class Kinase + GO ATP binding + associated
disease glioblastoma). Those are dropped. The glioblastoma framing in
particular should not be carried forward: Open Targets records no glioblastoma
association for the genes that filter surfaced, so it was a filter, not a
hypothesis.

Everything downstream of selection (the scripts, the QC criteria, the gotchas)
still applies and should be reused rather than rewritten.

## Where the project stands (2026-12-14)

Target selection is **finished**. AF3 has run on the approved queue and the
models have passed QC. See `README.md` for the full write-up with the selection
funnel; this file carries the conventions and the hard-won lessons.

Selection funnel: 186 Pharos targets -> 184 active -> 98 protein kinases -> 69
with no kinase-domain structure -> 67 with a usable domain annotation -> 39
catalytically competent -> 26 under 60% identity to a solved kinase -> **15**
biologically valid -> **5 approved AF3 jobs** (4 targets + the CDK2 benchmark).

**15 genes is not 15 jobs, and the last step is a choice rather than a filter.**
Four tier-2 genes carry both a trimmed and a full-length construct, so the 15
are 19 possible jobs. Tier 1 advanced in full (TSSK6, CDK20); tier 2 is a
conditional hold and advanced only for the Tdark whitespace candidates, of which
NRK was then excluded (59.5% identity to MINK1, borderline G-loop pLDDT 67, and
the only construct needing an unverified trim). README's "Stage 6" section has
the full reasoning - keep the two in step if the queue ever changes.

The approved queue (`--queue biology --benchmark CDK2`), all full-length
single-domain constructs, so no trim is assumed anywhere:

| Job | Role | Catalytic loop | DFG |
|---|---|---|---|
| `TSSK6_1-273_ATP_Mg` | target, tier 1 (contraception) | HRD135 | DFG154 |
| `CDK20_1-346_ATP_Mg` | target, tier 1 (HCC) | HRD127 | DFG145 |
| `PDIK1L_1-341_ATP_Mg` | target, Tdark whitespace | HRD164 | **DFG190** |
| `SBK2_1-348_ATP_Mg` | target, Tdark whitespace | YRD183 | DFG203 |
| `CDK2_1-298_ATP_Mg` | **benchmark**, not a drug target | HRD127 | DFG145 |

**CDK2 and CDK20 are different proteins** and the queue holds both. `CDK2` is
the benchmark (UniProt P24941, 298 aa, solved); `CDK20`/CCRK is the tier-1
oncology target (Q8IZL9, 346 aa, unsolved). They share a catalytic loop position
(HRD127) and a DFG position (DFG145), so those numbers do not disambiguate them
either. **Match job names and symbols exactly, never by prefix** — `"CDK2" in
name` and `name.startswith("CDK2")` both match CDK20 and will silently compare
the wrong protein. This has already produced one false validation failure.

The CDK2 benchmark has since been validated against PDB **1HCK** — see
"Benchmark validation" below. Seed consistency across `model_0..4` came out of
the same run.

Receptor prep and P2Rank pocket detection are also done — see those sections.

Pocket detection is done with both P2Rank and fpocket — see those sections.

The Enamine library is validated, 3D-prepared and filtered into per-target
screen sets — see "Ligand library: preparation and filtering".

Receptor PDBQT + boxes, the CDK2 control and the docking-vs-co-folding
comparison are done - see "Docking and validation".

**Top-ranked target: TSSK6** (chosen 2026-12-11). Tier-1 biology (non-hormonal
male contraception, inhibition is the goal, testis-restricted so no
disease-state safety burden) and **the only one of the four that fails no
criterion** - see `results/figures/fig09_why_tssk6.png` for the scorecard. SBK2
models better and CDK20 scores more druggable, but SBK2 and PDIK1L are tier 2
with unclear directionality, and CDK20 fails the docking rank test and needed a
trim that removed residues contacting the ligand. CDK20 is the clear second and
the better *disease* story if the poster wants oncology; that is a
presentational call, and all three of its caveats are statable.

**The pipeline is complete.** The TSSK6 screen ran (10,694 ligands, 114.9
core-hours), the top 1% was re-scored with Boltz-2, and `REPORT.md` writes the
whole thing up with figures in `results/figures/poster_figures/`. What is left
is listed below and none of it blocks the poster.

**Dropped by decision (2026-12-11), do not resurrect:** DoGSiteScorer, and
pruning the out-of-scope round-1 models. Neither is wanted.

### What is left to do, in order

1. ~~Convert the screen sets to PDBQT.~~ **Done** - see "Ligand PDBQT
   conversion". All 10,694 converted, zero failures, and TSSK6's set is a strict
   superset of the other four, so the one conversion serves every target.
2. ~~The screen itself.~~ **Done** - `results/screen_TSSK6_results/`, 10,694
   ligands, status `ok` for every one, **114.9 core-hours** (exhaustiveness 8,
   3 modes, seed 42, `--cpu 1`). Scores -11.010 to -5.010, median -7.999; the
   top 1% cutoff is -9.852. **The 222 core-hour estimate was ~2x pessimistic**,
   which with n=4 spanning 61-88 s is about as well as that sample could do.
   The cost note below is kept as the estimation record:

   **The screen's cost is measured, and it is far cheaper than first estimated.**
   A 4-ligand smoke test of `run_screen.py` on TSSK6 **at exhaustiveness 8**
   gave **61-88 s per ligand per core, mean 75 s** - **~222 core-hours** for
   10,694 ligands.
   Practical wall times for one target: ~2.3 days on 4 cores, **~28 h on an 8
   P-core M1**, ~22 h on a 10-core M1 Max. The n=4 sample is small and the range
   is wide, so treat these as an order of magnitude, not a schedule. Re-measure
   on whichever machine runs it:
   `run_screen.py --target TSSK6 --limit 1 --jobs 1`, then
   `hours = seconds * 10694 / 3600 / workers`.
   **This supersedes the earlier 5,000-10,000 core-hour figure, which was ~7x
   too pessimistic.** That estimate scaled from the ATP redock and assumed
   dropping from 15 torsions to 5 only halved the cost; in fact the
   degrees-of-freedom reduction matters far more, and a lead-like 24-heavy-atom
   ligand is much cheaper than ATP. Keep the lesson: scaling across a large
   change in ligand flexibility is unreliable, so say so when quoting such an
   estimate.
   **No GPU is needed, and none is available anyway** - see "Virtual screen".

2b. ~~Boltz-2 re-scoring of the shortlist.~~ **Done** - 107 compounds, see
   "Boltz-2 re-scoring of the screen hits" below.

3. **A cloud run still has a data problem.** `data/enamine/` is gitignored - 77 MB
   of 3D shards, 43 MB of PDBQT, and a 59.8 MB raw SDF that is account-gated at
   Enamine. A cloud session starts from the pushed branch and would have the
   scripts and receptors but **nothing to dock**, and cannot regenerate the
   library because the raw input is untracked too. Settle file transport first.
4. **Re-dock the shortlist at higher exhaustiveness** (pipeline step 6) -
   **still outstanding.** Screen parameters, as run: `--exhaustiveness 8
   --num_modes 3 --energy_range 3 --seed 42 --cpu 1` (one ligand per core,
   parallelised across ligands), padding-8 box, rigid receptor, default 0.375 A
   spacing. Re-dock hits at `--exhaustiveness 32-64 --num_modes 9`.
5. **Re-dock hits with `--stereo all`.** 8,730 of the screened compounds were
   docked in an arbitrary configuration; a hit among them means nothing about a
   specific enantiomer until this is done. This is the single most important
   caveat in the whole ligand pipeline.
6. **Check the CDK2 hits against ChEMBL.** CDK2 is in the screen as its positive
   control precisely so this is possible; a ChEMBL connector is available.
7. ~~PRODIGY-LIG~~ **validated, not yet applied** - see "PRODIGY-LIG". It is
   installed and its behaviour is characterised; what remains is running it on
   real hits once the screen produces them.
8. ~~Poster figures.~~ **Done** - `results/figures/`, fourteen matplotlib panels
   regenerable from the CSVs, plus six **ChimeraX** structural panels from four
   `.cxc` scripts. See that
   folder's README and `results/figures/poster_figures/README.md`.
9. ~~The write-up.~~ **Done** - `REPORT.md` at the repo root: title, authors,
   abstract, introduction, objectives, methodology, results, discussion,
   conclusions and perspectives, references, with every figure embedded.
10. **Screen the other four targets.** Only TSSK6 has been screened. Receptors,
   boxes and ligand sets exist for CDK20, PDIK1L, SBK2 and CDK2, and CDK2's set
   is what makes item 6 possible.

Round-1 models (NEK3, NIM1K, STK32C) are still in `data/af3_models/` but are
**out of scope** — they came from the superseded narrower selection.

## Repo conventions

- Python environment is managed with **uv**. `pyproject.toml`, `uv.lock` and
  `.python-version` are committed; `.venv/` is not.
- Run things with `uv run python ...` or activate `.venv` first.
- Add packages with `uv add <pkg>`, never bare `pip install`. After adding a
  package, restart the Jupyter kernel — a running kernel does not see it.
- Dependencies in use: pandas, numpy, requests, gemmi, rdkit, meeko, scipy,
  biopython, **prodigy-lig** (1.1.4, needs only numpy + biopython) and
  **matplotlib** (figures); ipykernel in the `dev` group.
- **`uv sync` prunes anything the lockfile does not list.** Everything must be
  declared or it gets deleted: scipy is imported by `meeko.receptor_pdbqt` but
  not declared by meeko, and without ipykernel declared, a sync kills the
  notebook kernel.
- VS Code: `.vscode/settings.json` sets the interpreter to `${workspaceFolder}/.venv/bin/python`
  and `jupyter.notebookFileRoot` to `${workspaceFolder}`, so **relative paths in
  notebooks resolve from the repo root**, not from the notebook's folder.
- `.vscode/` is gitignored.

### Paths

```
data/raw/pharos/        Pharos CSV exports (query results.csv etc.)
data/af3_inputs/        AlphaFold Server / local AF3 job JSONs
data/af3_models/        unzipped AF3 job folders (one per job)
data/prepared/          apo receptors, reference ligands, PDBQT, box files
data/enamine/           Enamine library, 3D shards and screen sets (gitignored)
results/                CSV outputs of the selection and QC steps
results/figures/        poster figures + pml/ render scripts (tracked)
scripts/                standalone scripts
```

`data/enamine/`, `data/raw/`, `*.pdbqt` and raw Vina output are gitignored;
`data/structures/` and `results/summary/` are explicitly un-ignored. Note
`*.zip` is gitignored, which also hides the Pharos download zips — keep the
extracted CSVs instead.

## Target selection, step by step

Each step writes a CSV to `results/` so the selection is auditable in the
report.

### 1. Structure and size filter → `results/pdb_check.csv`

For each UniProt accession in the Pharos export, query the UniProt REST API in
batches (`https://rest.uniprot.org/uniprotkb/search`, fields
`accession,length,xref_pdb`, TSV) and add `length`, `pdb_ids`, `n_pdb`.

Keep: `n_pdb == 0` and `length <= 600`.

Caveats to carry forward:
- 1-2 PDB entries do not automatically disqualify a target — the entry may cover
  a different domain (a PDZ domain, say) or be a fragment. Check what the entry
  actually covers before dropping an otherwise good candidate.
- Merged or retired accessions come back with empty fields; print them rather
  than silently dropping them.

### 2. Catalytic competence → `results/catalytic_check.csv`

**Superseded by step 3.** Kept for the audit trail and for the lessons at the
end of this section; do not reuse its motif patterns or its windowed search.
The notebook script searches for kinase motifs
**inside the UniProt-annotated kinase domain**, allows the common variants, and
cross-checks motif positions against UniProt's annotated residues:

- G-loop `G.G..[GASV]`
- catalytic Lys `[VAILMYF]A[VILMAC]K` (the K is the last residue of the match)
- HRD `[HY][RGK]D` (the D is the last residue)
- DFG `D[FLYWM][GNASE]`
- APE `A[PL]E`

Searched in that order, each within a window after the previous one. Two
derived columns, `K_matches_atp` and `D_matches_active`, test whether the motif
position agrees with UniProt's `Binding site` (ATP) and `Active site`
annotations. Both true is strong evidence of a working ATP pocket.

Hard lessons from the first round:
- **A naive `"HRD" in seq` substring test is worthless.** It hits by chance
  outside the kinase domain and misses real variants. Position matters.
- Variants are normal and not disqualifying: STK32C has **DFN** not DFG and
  **YAMK** not VAIK, and it is a perfectly good active kinase (K122 and D216
  match UniProt's annotations exactly).
- The motif scan does not apply to non-protein kinases (lipid, inositol, tRNA
  kinases). For those, rely on annotated active/ATP sites alone.
- Missing UniProt annotation means "not curated", not "inactive" — common for
  Tdark entries.

Drop targets with no HRD-like motif anywhere in the kinase domain and no
corroborating annotation.

### 2b. Kinase-domain structures, not just any structure → `results/pdb_kinase_domain_check.csv`

`scripts/check_kinase_domain_pdb.py`. `n_pdb == 0` is the wrong test: OBSCN has 25
PDB entries and KALRN 13, all of Ig/FN3/DH/PH domains, with nothing on the kinase
domain. The script parses each PDB cross-reference's chain ranges and keeps an
entry only if it covers >= 50% of the UniProt kinase domain (`MIN_COV`). It also
drops the 86 non-protein kinases that Pharos's "IDG family = Kinase" sweeps in
(AK, PFK, NME, GK, PANK, PCK, IP6K, PIP5K ...), keeping pseudokinases.

Result: of 98 human protein kinases in the Pharos export, 69 have no
kinase-domain structure — all 16 Tdark ones among them. PRKY and NME2P1 have
deleted UniProt entries and cannot be checked.

Caveat: MASTL is a false negative. UniProt gives its kinase domain as 35-835
because of a large insert; the crystallised construct has the insert removed, so
coverage reads 32% although the domain is solved. PLK5 is annotated with a
truncated domain (1-65) and is not a usable target.

### 3. Tier the survivors → `results/af3_candidates.csv`

`scripts/select_af3_targets.py`. Three things step 2 missed:

**The motif scan needs relaxing and anchoring.** The notebook version searches
each motif in a tight window after the previous one (`within=40`), which
false-negatives kinases with insertions, and its `[HY][RGK]D` pattern is too
narrow. Real catalytic loops in this set include **HLD** (MOS, TRIO, KALRN,
SPEG, OBSCN, ANKK1), **HSD** (AATK, LMTK2), **HAD** (UHMK1), **YRD** (SBK2) and
**LLD** (PKDCC). So: leave the middle residue free, and when the entry is
curated take the catalytic Asp from UniProt's `Active site` rather than from the
regex. Require a DFG-type Asp 10-45 residues downstream, and require the beta3
Lys and G-loop to sit >= 50 and >= 60 residues upstream — without that spacing
check a Lys inside the catalytic loop gets mistaken for the beta3 Lys (ADCK5).
Uncurated entries (no `Active site`, common for Tdark) are judged on motifs
alone, never called inactive for lack of annotation.

**"No structure" is not the same as "no template".** Each candidate's kinase
domain is aligned against every human protein kinase that does have a PDB entry;
`ident_to_solved` is the identity to the closest. The highest-novelty Tdark hits
are retrogenes of solved kinases and are worthless as unsolved targets:
**PDPK2P 99.6% PDPK1, CSNK2A3 98.6% CSNK2A1, CSNK1A1L 92.6% CSNK1A1**, and
MASTL 100% GWL. Also redundant: MAST2/3/4 (~90% each other), WNK2/4, ACVR1C
(83.8% TGFBR1 — a weak choice for a no-structure story, despite being submitted
in round 1), MAP3K6 79.9% MAP3K5, MAPK4 75.1% MAPK6, CDKL4 73.1% CDKL1,
STK32C 69.3% STK32A. Cut at `MAX_IDENT = 0.60`. This explains why Pharos
novelty ranks these first: a duplicate gene has no literature precisely because
it is a duplicate.

Tiers: `A_submit` (26), `B_redundant_with_solved_homologue` (13),
`B_domain_too_large`, `C_degenerate_atp_site` (annotated but no DFG — WNK2/4,
STYK1, RPS6KL1, ADCK2), `C_uncurated_no_motifs` (22, the established
pseudokinases: SCYL1/2/3, NRBP1/2, CAMKV, TRIB3, STRADB, ALPK2/3, PSKH2 ...).

### 4. Pre-AF3 sanity check → `results/afdb_plddt_check.csv`

`scripts/afdb_plddt_check.py`. AlphaFold **DB** is EBI's database of precomputed
AlphaFold2 monomer models — nothing is predicted here, the models are downloaded
and pLDDT is read from the B-factor column. Free, so it runs before any AF3
quota is spent: a poor apo ATP site predicts a poor co-fold.

It **eliminated nothing** and is a screen, not a filter. It is also not the AF3
QC below, which needs a co-folded ligand an apo model does not have. It does
report the length of any low-confidence run at either terminus, which is what
flagged NRK's first 16 residues.

Four of 26 cannot be checked: TRIO, KALRN and SPEG have kinase domains past the
end of their AFDB fragment, and OBSCN (7968 aa) has no AFDB model.

### 5. Biology triage → `results/af3_jobs_biology_filtered.csv`

`scripts/apply_biology_filter.py`, criteria in `biology-filter.md`. Everything
before this is sequence and structure; this asks whether an ATP-competitive
inhibitor of the kinase would be a sensible thing to make. **It is a manual
curation** — the script holds a hand-written table and recomputes nothing.

26 genes -> tier 1 (2), tier 2 conditional (13), tier 3 drop (11).

Lessons worth keeping:
- The hard gates are directionality and catalytic dependency. Drop tumour
  suppressors and negative regulators (MATK inactivates Src-family kinases, so
  inhibiting it *de-represses* oncogenic signalling), anything needing agonism
  (AMHR2), anything whose driver is a different domain (TRIO and KALRN are
  RhoGEF-driven), and GWAS bystanders (ANKK1 sits next to the causal *DRD2*).
- **This stage removes what the structural stages liked best.** PKDCC was the
  single most structurally distinct kinase at 14.9% identity and still fails, on
  loss-of-function skeletal dysplasia.
- **And it promotes what Pharos Novelty buried.** CDK20 has near-bottom Novelty
  and the best in vivo evidence of any candidate. Both tier-1 genes would have
  been missed by a Novelty-ranked shortlist. Never rank on Novelty.
- A Tdark kinase with no functional evidence goes to tier 2, never tier 1 on
  invented biology and never tier 3 merely for being understudied.
- Say "uncertain" rather than guessing. NIM1K's reported breast-cancer variant
  association could not be confirmed and is flagged, not asserted.

## AlphaFold3 inputs

`scripts/make_af3_inputs.py` reads `results/af3_candidates.csv`, applies the
construct rules below and writes `results/af3_jobs_<stem>.csv` plus the job file.

```bash
uv run python scripts/make_af3_inputs.py --queue biology --benchmark CDK2
```

`--queue biology` is the approved 5-job queue; `--all` emits every tier-A
candidate (30 jobs) and is kept only as the audit trail of what stage 5 removed.
`--benchmark` appends a positive control: benchmarks are **not** drug targets,
are not in the candidate CSV, and read their kinase domain straight from UniProt.

**Why a benchmark exists.** Every candidate was selected for having no
experimental structure, so the queue alone cannot say whether AF3 co-folding or
Vina docking got the answer right. CDK2 is solved with ATP + Mg2+ (1HCK, 1.9 A),
which supplies that ground truth. Allowed by criterion 5 of `biology-filter.md`,
which permits tagging a target as a Positive Control / Benchmark.

Script builds either one combined AlphaFold Server file or one JSON per protein
for local AF3. Each job = protein chain + `CCD_ATP` + 1 `MG`.

Conventions that worked:
- Job name encodes the construct: `SYMBOL_<start>-<end>_ATP_Mg`.
- Large or multidomain proteins get a **trimmed** construct: the UniProt kinase
  domain plus 25 residues of padding each side. Receptors (e.g. ACVR1C) must be
  trimmed — the extracellular and transmembrane parts are irrelevant and hurt
  the model.
- For borderline cases, submit **both** trimmed and full-length, then pick on QC.
  Trimming occasionally changes the fold, and the pair lets you check it didn't.
- Validate the JSON before uploading: parse it, check job count and uniqueness,
  check sequence lengths match the ranges in the names, check for non-standard
  residues, and check that each trimmed sequence is exactly that slice of the
  full-length one.

## AF3 model QC

`scripts/af3_qc.py` → `results/af3_qc.csv`. Scores the five approved jobs; the
round-1 models are out of scope. Extract the archives from `data/af3_outputs/`
into `data/af3_models/` first — in git, the MSAs, templates and `full_data`
PAE matrices are ignored and only the CIFs and confidence summaries are kept.

**Measured (2026-12-10), model_0 of each job:**

| Job | pocket pLDDT | ATP ipTM | clash | hinge H-bonds | Lys→P | DFG Asp→Mg | verdict |
|---|---|---|---|---|---|---|---|
| SBK2 | 89.8 | 0.79 | 0 | 2 | 2.68 | 2.04 | pass |
| PDIK1L | 87.1 | 0.65 | 0 | 2 | 2.86 | 1.91 | pass |
| TSSK6 | 86.0 | 0.66 | 0 | 2 | 2.53 | 2.13 | pass |
| CDK2 (benchmark) | 94.1 | 0.78 | 0 | 2 | 2.86 | 2.19 | pass |
| CDK20 | 79.8 | 0.70 | 0 | 2 | 3.07 | 2.65 | borderline |

- **The benchmark validated the co-folding.** CDK2 reproduced the known contacts
  exactly: N1 to Leu83 backbone N, N6 to Glu81 backbone O, Lys33 2.86 A from the
  phosphates, Asp145 2.19 A from Mg2+. Independent evidence the method works here.
- Every model places the same canonical adenine pair — N1 to a backbone N, N6 to
  the backbone O two residues earlier — so no target has a scrambled pocket.
- **CDK20 is borderline, not broken**: 79.8 against a bar of 80, with
  `fraction_disordered` 0.10. Its catalytic geometry is fine. **Re-judged after
  the trim and it clears the bar: 85.3** — see "Receptor and ligand
  preparation". The 79.8 in this table is the untrimmed model and is kept as the
  QC record, not as the current verdict.
- Report which checks failed, never a single coarse grade. A collapsed grade once
  ranked CDK20 (0.2 below bar) worse than a model whose Mg2+ looked 31 A out.

Read `*_summary_confidences_0.json` and `*_model_0.cif` from each job folder.
Chain A = protein, B = ATP, C = MG. The CIF B-factor column holds **pLDDT**.

Metrics that decided the first round:

| metric | how | bar |
|---|---|---|
| pocket pLDDT | mean B-factor of protein atoms within 4.5 A of ATP | > 80 |
| ligand ipTM | `chain_iptm[1]` | higher is better |
| fraction disordered | `fraction_disordered` | lower is better |
| clashes | `has_clash` | must be 0 |
| hinge H-bonds | ATP N1/N6/N7 to backbone N/O within 3.5 A | the canonical pair should be present |
| catalytic Lys | NZ to ATP phosphate oxygens | ~3-4 A |
| DFG Asp to Mg2+ | OD1/OD2 to Mg | ~4 A or closer |

Judge the pocket, not the global scores: a long disordered tail tanks pTM
without affecting the ATP site. That is why trimmed constructs won for both
STK32C and NEK3 despite lower `ranking_score`.

## Benchmark validation: CDK2 vs 1HCK

`scripts/validate_cdk2_1hck.py` → `results/cdk2_1hck_validation.csv` and
`data/structures/cdk2_model_0_on_1hck.cif` (model_0 in the crystal frame, for
figures). The crystal is cached at `data/structures/pdb/1hck.cif`.

1HCK and the AF3 construct share UniProt numbering exactly — both are P24941
1-298, and 1HCK is missing only 37-40, a disordered loop — so 294 residues map
one to one with no alignment. The script asserts the residue identities match
rather than trusting the numbers.

**Measured (2026-12-10), pocket frame, model_0: ATP RMSD 0.39 A.**

| frame | CA RMSD | ATP | adenine | ribose | triphosphate | Mg2+ |
|---|---|---|---|---|---|---|
| global (294 CA) | 0.51 | 0.40 | 0.24 | 0.47 | 0.43 | 0.37 |
| pocket (22 CA) | 0.33 | 0.39 | 0.23 | 0.48 | 0.42 | 0.36 |

Seed consistency, ATP RMSD in the pocket frame: 0.39, 0.40, 0.47, 0.40, 0.40 for
`model_0..4`. The pose is not a lucky seed.

Contacts, model_0 against the crystal (A): ATP N1 to Leu83 N 3.27 vs 3.28,
N6 to Glu81 O 2.84 vs 2.79, Lys33 NZ to phosphate 2.86 vs 2.91, Asp145 to Mg2+
2.19 vs 2.10. The QC script's numbers were right.

Conventions that matter here:

- **Report two superposition frames.** Global fit answers "is the model usable",
  pocket fit (residues within 4.5 A of the crystal ATP, same cut as `af3_qc.py`)
  answers "is the binding mode right". Quote the pocket frame for the ligand, or
  a shifted activation loop elsewhere leaks into a number meant to be about the
  pose. Here they agree to 0.01 A, which is itself the finding.
- **Split ATP into adenine / ribose / triphosphate.** The triphosphate is
  solvent-exposed and chelates the Mg2+, so it moves first; a whole-molecule
  number hides whether the recognition element is seated on the hinge. Same
  reasoning as reading the Vina ATP control.
- **Permute the equivalent terminal phosphate oxygens** ({O1A,O2A},
  {O1B,O2B}, {O1G,O2G,O3G}) before taking the RMSD. O3A and O3B are bridging
  and are *not* equivalent. Without this the RMSD is inflated by an arbitrary
  naming choice. AF3 and the PDB happen to use identical CCD atom names and
  order for ATP, so the atoms match by name.
- **Expect two different ATP numbers, and know which is which.** Measuring
  `cdk2_model_0_on_1hck.cif` against the crystal in a viewer, atom name to atom
  name, gives **1.24 A**, not 0.39 — AF3 labels all six terminal phosphate
  oxygens the other way round. It is a labelling difference, not a
  displacement: the three P atoms agree to 0.29-0.41 A and the bridging O3A/O3B
  to 0.56/0.16 A. The CSV carries both as `atp_rmsd_pocket` and
  `atp_rmsd_pocket_namematched`. 0.39 is the one to report.

**Caveats to state in the report, not to bury.** This is a recall test, not a
blind prediction: 1HCK was deposited in 1996, long before AF3's training cutoff,
and AlphaFold Server ran with `useStructureTemplate: true`, pulling four CDK2
holo templates (6Q4G, 1OIT, 6GUE, 2IW8 — not 1HCK itself, and templates supply
protein structure only, not the ligand). 0.39 A is therefore an upper bound on
accuracy for the unknown targets. What makes it still transferable is that the
four real targets were templated the same way, from homologous kinases with four
hits each (TSSK6 2HAK/5ES1/2R0I/2QNJ, CDK20 1VYW/1AQ1/6Q4G/1W98, PDIK1L
4MVF/3DFA, SBK2 4JG8/2WNT/4JG6/2QR7), so the benchmark is representative of the
pipeline as actually run.

## Receptor and ligand preparation

**Done (2026-12-10)** by `scripts/prepare_receptors.py` →
`results/receptor_prep.csv`, writing `data/prepared/<SYMBOL>_apo.pdb` and
`<SYMBOL>_ATP_ref.sdf`. The tag is the gene symbol, matched exactly from the job
CSV — never by prefix.

| Symbol | model | apo | N-term trim | C-term trim | pocket pLDDT before → after |
|---|---|---|---|---|---|
| TSSK6 | 273 | 266 (2-267) | 1 (pLDDT 55) | 268-273 (51) | 86.0 → 86.0 |
| CDK20 | 346 | 304 (1-304) | — | 305-346 (36) | **79.8 → 85.3** |
| PDIK1L | 341 | 330 (6-335) | 1-5 (45) | 336-341 (54) | 87.1 → 87.1 |
| SBK2 | 348 | 309 (23-331) | 1-22 (42) | 332-348 (41) | 89.8 → 89.8 |
| CDK2 | 298 | 298 (1-298) | — | — | 94.1 → 94.1 |

- **CDK20's borderline QC verdict is resolved: 79.8 → 85.3, over the bar.** Its
  disordered C-terminal tail reaches into the ATP site — Arg305 at 2.8 A and
  His319 at 2.72 A with pLDDT 37 — so those atoms were being counted in the QC
  pocket pLDDT and dragging it down. The catalytic geometry was always fine.
  This is the NIM1K lesson again, and worse: the tail was *inside* the pocket,
  not 9.4 A away. Trimming a residue that contacts the ligand is correct here,
  but it must be said in the methods, so the script prints every such residue.
- **CDK2 needs no trim at all**, and its only sub-70 stretch is 36-42 — the same
  loop 1HCK could not resolve. Prediction and crystal are disordered in the same
  place, which is a small extra endorsement of the benchmark.
- The trim rule is one threshold, AlphaFold's own: walk in from each terminus
  while the residue's mean pLDDT is < 70, stop at the first confident residue.
  No per-target tuning. Internal low-confidence loops are left alone — cutting
  them would break the chain, and they are not what distorts a box.
- Pre-trim pocket pLDDT reproduces `af3_qc.py` for all five, so the two scripts
  agree on the pocket definition.
- The reference ligand's **stereochemistry is read off the AF3 coordinates**
  (`AssignStereochemistryFrom3D`), not inherited from the SMILES template, then
  checked against the CCD descriptor. All five are beta-D-ribose. Take bond
  orders from the flat CCD SMILES; do not trust a SMILES typed from memory, and
  note the CCD's `SMILES_CANONICAL` carries spurious `[P@]`/`[P@@]` tags, since
  a phosphate with two OH and one =O is not a stereocentre.

The original recipe, for reference:

1. **Strip ATP and Mg2+** from the model before pocket detection and before
   docking.
   The model is holo-like; leaving the ligand in defeats pocket detection.
2. **Trim low-confidence termini.** Check the pLDDT of the terminal residues and
   their distance to the ATP site. In the NIM1K model the C-terminal CaaX tail
   (425-436, mean pLDDT 37) was draped 9.4 A from the ligand — close enough to
   corrupt pocket detection and the box. Delete such tails and say so in the
   methods.
3. **Reference ligand.** Extract the co-folded ATP coordinates, assign bond
   orders from a SMILES template with
   `AllChem.AssignBondOrdersFromTemplate`, add hydrogens, write SDF.
4. **PDBQT and box** in one Meeko call — no separate pdb2pqr step needed:

```bash
mk_prepare_receptor.py --read_pdb <tag>_apo.pdb -o <tag> -p -v \
    --box_enveloping <tag>_ATP_ref.sdf --padding 5
mk_prepare_ligand.py -i <tag>_ATP_ref.sdf -o <tag>_ATP_ref.pdbqt
```

Padding 5 for the ATP redocking control, 8 for the Enamine screen.

## Ligand library: preparation and filtering

**Library:** `Enamine_Kinase_Hinge_Binders_Library_plated_24000cmpds_20261025`,
24,000 compounds, delivered as CSV + SMILES + SDF. Currently at
`data/raw/ligands_raw/`; `data/enamine/` is its documented home and both are
gitignored, so **it is never pushed** — the SDF alone is 59.8 MB, past GitHub's
50 MB warning. Record the version and date here instead, which is what this
paragraph is for.

Validated clean: 24,000 records in all three formats, unique catalog IDs,
identical ID sets, SMILES byte-identical between CSV and SMILES file, zero RDKit
parse failures, no net formal charge, 23,578 Lipinski-clean. Properties: MW
median 341, ClogP median 2.36, TPSA median 74, RotBonds median 5, heavy atoms
median 24 (max 38 after desalting).

**Gotcha: the CSV's first line is Excel's `sep=,` hint, not the header.**
`pd.read_csv` needs `skiprows=1` or every column collapses into one.

### 1. 3D preparation → `scripts/prepare_ligand_library.py`

Three things stop the delivered files being docked:

- **The SDF is 2D** — header says `RDKit 2D`, every Z is 0.0000. ETKDGv3 embed
  + MMFF94 minimisation (UFF fallback).
- **138 multi-component SMILES** (salts/mixtures) → largest fragment kept. The
  vendor's own `MW (desalted)` topping out at 544 against a raw 611 is the same
  138 compounds showing up as the gap.
- **8,730 of 24,000 (36%) have an unassigned stereocentre**, median 1, max 6.

Reads the **CSV, not the SDF**: the 2D coordinates are useless and the SDF's
wedge bonds carry no stereochemistry the SMILES lack — checked over 3,000
compounds, stereo perception is identical.

**Stereo policy: one isomer per compound** (`--stereo one`), so the screen stays
at 24,000 instead of the ~37,000 full enumeration would give. **State the cost:
for those 8,730 the docked configuration is arbitrary, so a hit among them may
have been scored in the wrong configuration** and must be re-examined with
`--stereo all` before its rank means anything — the focused re-dock of the hits
(pipeline step 6) is the place for that. A plated compound with an unspecified
centre is often physically a racemate anyway, so one configuration is not a
claim about the well either.

**Measured (2026-12-11): 23,956 of 24,000 built (99.8%)**, all MMFF94, 138
desalted, 8,730 with an arbitrary configuration, 12 shards and 91.6 MB. The 44
failures are all `embed_failed` and are not size-related (median 25 heavy atoms
against the library's 24); 11 of them fall inside `pass_core`, which is why the
filter has to check availability.

Fully deterministic: fixed seeds for both stereoisomer choice and embedding,
verified by two runs producing a **byte-identical SDF**. Every record carries
`input_smiles` and `chosen_smiles`, so any pose traces back to the exact
molecule docked. Output is sharded 2,000 per file into
`data/enamine/screen_3d/` (gitignored), which suits batching Meeko
(`--multimol_outdir`) and parallelising Vina later.

### 2. Filtering → `scripts/filter_library.py`

Two stages, and they are different kinds of claim:

- a **shared lead-like filter**, about compound quality, identical for all targets
- a **per-target size cap** from pocket volume — a *size proxy*, one number per
  molecule. **Not a geometric or shape filter**; real geometric fitting is what
  Vina does. Do not call it geometric in the report.

Only the cap varies, so the per-target sets are **nested, not disjoint**.

| criterion | used here | AKT1 screen used | marginal removals |
|---|---|---|---|
| HBD | 1-3 | 1-3 | 902 |
| cLogP | 1.0-4.5 | 1.5-3.8 | 3,378 |
| logS | > -5.0 | > -4.5 | 4,347 |
| TPSA | 50-120 | 50-100 | 1,085 |
| RotBonds | <= 8 | <= 6 | 220 |
| MW (desalted) | 250-500 | 300-450 | 209 |
| HBA | **not applied** | 3-7 | 70 |

`pass_core`: **10,705 of 24,000 (44.6%)** on chemistry alone; **10,694 after
requiring a 3D structure.**

**`filter_library.py` depends on `prepare_ligand_library.py` having run, and
must be re-run after it.** You can only dock what was actually built: 44 of
24,000 fail to embed, and 11 of those sit inside `pass_core`. Without that check
the screen sets name ligands that have no 3D structure - they vanish silently in
the docking run and every "screened N compounds" figure is wrong. `has_3d` is
kept as its own column rather than folded into `pass_core`, so the funnel still
reports chemistry and availability separately. Run standalone with no prep CSV
present, the script warns and assumes everything is available.

**Why not reuse the AKT1 numbers.** An earlier AKT1 screen of this same library
used the right-hand column; applied here it keeps 3,858 (16%).

- **Its target-specific criteria earn nothing on this library.** HBD and HBA
  were justified via AKT1 contacts (Ala230, Lys179) but remove 441 and 70
  compounds at the margin, because Enamine has already pre-selected for hinge
  binding — 91.5% and 96% pass before filtering. The cut is actually made by
  cLogP and logS, which are generic. HBA is dropped for earning 70; HBD >= 1 is
  kept, because a hinge donor is a real structural requirement.
- **cLogP 1.5-3.8 is tight for kinase chemotypes** — it rejects a
  sorafenib-like compound at ~4.1.
- **The residues in the AKT1 justifications are AKT1's.** Ours differ, and all
  five show the canonical pair, so quote these:

| Target | hinge NH (donates to ATP N1) | backbone C=O (accepts from N6) |
|---|---|---|
| TSSK6 | Ala93 | Glu91 |
| CDK20 | Met84 | Glu82 |
| PDIK1L | **Cys122** | Asp120 |
| SBK2 | Val140 | Glu138 |
| CDK2 | Leu83 | Glu81 |

### 3. The per-target size cap is near-vacuous — say so

fpocket volumes span 2.7x (CDK20 753 A^3 to TSSK6 2069 A^3), which is the honest
reason to vary the cap. But:

- A naive `0.55 * volume / 20 A^3 per heavy atom` gives CDK20 a ceiling of **21
  heavy atoms, below the library median of 24 and contradicted by our own
  structures** — ATP itself is 31 heavy atoms, co-folded into that pocket and
  passing QC. An apo volume understates a cleft that opens on binding. So the
  cap is **floored at ATP's 31**.
- With that floor, the sets come out **10,541 to 10,694 — a 1.4% spread**.
  Only 5.7% of the library exceeds 31 heavy atoms and none exceeds 38.

**Final screen sets (2026-12-11)**, after chemistry, the size cap and the
3D-structure requirement:

| Target | Pocket vol | Raw cap | Applied cap | Ligands | Hinge |
|---|---|---|---|---|---|
| TSSK6 | 2069 A^3 | 57 | 57 | 10,694 | Ala93/Glu91 |
| PDIK1L | 1617 A^3 | 44 | 44 | 10,694 | **Cys122**/Asp120 |
| SBK2 | 1281 A^3 | 35 | 35 | 10,692 | Val140/Glu138 |
| CDK2 | 1055 A^3 | 29 | **31** (floored) | 10,541 | Leu83/Glu81 |
| CDK20 | 753 A^3 | 21 | **31** (floored) | 10,541 | Met84/Glu82 |

**So the per-target differentiation does essentially nothing on this library,
and the report should say that rather than implying five tailored sets.** The
library is already narrowly lead-like; there is nothing for a size cut to bite
on. Keep the mechanism — it is correct and would matter for a broader library —
but do not claim it shaped the screen.

*If real differentiation is wanted*, pocket **hydrophobicity** would bite far
harder than size: centring each cLogP window on it gives CDK20 5,470 against
PDIK1L 9,607. Not applied, and flagged as shaky, because fpocket's two
hydrophobicity measures disagree — CDK20 has the **highest** Hydrophobicity
score (31.7) but the **lowest** Apolar SASA (157), since one is a per-residue
density and the other an absolute area that scales with pocket size. Pick
deliberately or not at all.

### 4. Conventions

- **CDK2 gets a screen set too, as the screen's positive control.** Same
  argument as the co-folding benchmark: screening only unsolved targets leaves
  nothing to say the protocol behaves sensibly. CDK2 is the one target whose
  hits can be checked against known chemistry in ChEMBL.
- **Filter as a selection over the prepared set, never by re-running the 3D
  prep.** All 24,000 are prepared once; each target picks IDs. That keeps the
  unfiltered set available for a sensitivity check — would the top hit have
  survived a tighter filter?
- **`results/library_filter.csv` is deliberately trimmed** to Catalog ID,
  heavy atoms and the pass/select flags as 0/1 — 897 KB rather than 6.6 MB.
  SMILES and the two REAL-analog URL columns were ~3.8 MB of that and are
  reproducible by joining the library CSV on Catalog ID. The file's job is to
  record how the funnel was applied, which the flags alone do; the per-target
  files under `data/enamine/screen_sets/` carry the full properties for use.
  Those are gitignored, but every one is reconstructible from this audit.
- **ATP fails every one of these criteria** (MW 507, cLogP -1.63, HBD 7, TPSA
  279, RotBonds 8). Expected — it is a cofactor, not a drug — but it means the
  redock control ligand and the screen population are chemically unalike. The
  control validates *geometry*, not scoring for the screen set.

## Docking and validation

**Measured (2026-12-11).** Two scripts, deliberately split, sharing
`scripts/ligand_rmsd.py` so they must measure identically:

| script | scope | reference | output |
|---|---|---|---|
| `atp_redock_control.py` | CDK2 only | **1HCK crystal ATP** | `results/atp_redock_control.csv` |
| `docking_vs_cofolding.py` | the four targets | co-folded ATP | `results/docking_vs_cofolding.csv` |
| `crystal_receptor_control.py` | CDK2, two receptors | **1HCK crystal ATP** | `results/crystal_receptor_control.csv` |

**Only CDK2 is a control; for the four targets this is a method comparison.**
CDK2 has a
crystal, so both methods can be scored against experiment. The four were
selected for having no structure, so for them a redock reports method
*agreement*, not accuracy: a low RMSD could equally be two methods failing the
same way, and nothing in a target's own data says which to believe. Never write
those four up as a validation.

### The control: CDK2 against 1HCK

The Vina pose is in the AF3 model frame, so 1HCK is superposed onto the apo
model on the 22 pocket CA atoms (RMSD 0.33 A, matching stage 8) and the
**crystal** ATP is carried into the model frame. The crystal is what moves; the
docked pose is never touched, because moving it is what would hide a placement
error.

| comparison | whole | adenine | ribose | triphosphate |
|---|---|---|---|---|
| AF3 co-fold vs crystal | **0.39** | 0.23 | 0.48 | 0.42 |
| Vina **top-scored** vs crystal | 2.42 | **2.84 FAIL** | 0.69 | 2.83 |
| Vina best-by-adenine (pose 4/9) | 1.97 | **0.34** | 1.39 | 2.91 |
| Vina best-by-whole (pose 7/9) | **0.42** | 0.39 | 0.45 | 0.42 |

Two of the nine poses have essentially correct adenine (0.34 and 0.39 A) at
ranks 4 and 7, while the top-ranked pose sits 2.84 A out. The whole nine-pose
ensemble spans 0.34 kcal/mol, inside Vina's own error, so the ranking here is
effectively noise.

**This section used to read "Vina's search succeeded and its scoring function
failed". That attribution is wrong - see "The receptor, not the scoring
function" below.** Every number above stands; what does not is blaming the
scoring function, because this redock is into the AF3 apo model and the control
never tested the receptor. Docked into a receptor built from 1HCK, Vina ranks
the crystal pose first.

Consequence for everything downstream, and this part is unaffected: **judge a
redock on whether the reference pose appears in the ensemble, not on whether
Vina ranked it first.**

### The receptor, not the scoring function

**Measured (2026-12-16)**, `scripts/crystal_receptor_control.py` ->
`results/crystal_receptor_control.csv` and
`results/pocket_sidechain_deviation.csv`, figures `fig13` and `fig14`. The same
ligand, the same box file, `--cpu 1`, two receptors.

| arm | exh | box | top adenine vs crystal | best in ensemble | its rank | ranked 1st |
|---|---|---|---|---|---|---|
| AF3 model | 32 | pad 5 | **2.92** | 0.34 | 4 of 9 | no |
| **1HCK crystal** | 32 | pad 5 | **0.38** | 0.33 | 4 of 9 | **yes** |
| AF3 model | 8 | pad 8 | **2.83** | 0.37 | 2 of 3 | no |
| **1HCK crystal** | 8 | pad 8 | **0.45** | 0.45 | 1 of 3 | **yes** |

- **Swap the receptor and the ranking comes right, at both search strengths.**
  The model arm re-runs the published control on this machine rather than
  reading the stored CSV, because `vina --seed` reproduces only for a fixed
  binary *and* thread count; it reproduces the stored result (2.92 vs 2.84, same
  rank-4 pose at 0.34).
- **The mechanism is the side chains.** Pocket backbone agrees at 0.36 A and the
  co-folded ATP at 0.39 A, but the same pocket's side chains are **0.97 A** out
  - Thr14 1.99, Phe82 1.82, Glu81 1.52, Gln131 1.42, Glu12 1.36. Phe82 and
  Glu81 are the hinge. **No QC metric in this project reports that number**:
  pocket pLDDT, ATP RMSD and CA RMSD are all blind to it.
- **Both receptors get the same box**, asserted by the script rather than
  assumed, so the receptor is the only variable.
- **Caveats to state, not bury.** Redocking ATP into its own cognate crystal is
  self-docking, the most optimistic case there is, so part of the crystal arm's
  success is the easiness of the test. And this is one protein with one ligand:
  the direction is unambiguous, the magnitude is not generalisable.
- **An earlier hypothesis - that the screen's bigger box and exhaustiveness 8
  had under-powered the search - was tested and is false.** CDK2 at screen
  settings still finds the crystal pose (0.37 A, rank 2 of 3) and TSSK6 recovers
  its co-folded ATP at 0.97 A **ranked first**. Search strength is not what ails
  the screen. The TSSK6 arm is scored against the co-folded ATP of its own
  model, so it is self-consistency, not accuracy.

### Docking vs co-folding on the four unsolved targets

| Symbol | top adenine | ranked 1st? | best adenine | its rank | its score |
|---|---|---|---|---|---|
| TSSK6 | 0.99 | yes | 0.78 | 5/9 | -7.304 |
| CDK20 | 2.91 | no | 1.12 | **9/9** | -6.590 |
| PDIK1L | 1.02 | yes | 1.02 | 1/9 | -7.576 |
| SBK2 | 0.46 | yes | 0.46 | 1/9 | -8.701 |

- **The co-folded pose is present in Vina's ensemble for all five targets**
  (adenine 0.34-1.12 A), but ranked first for only three. CDK20's agreeing pose
  is ranked **dead last of nine**, which is not a method disagreement - it is the
  same ranking failure the CDK2 control exposes. Without the control, CDK20 would
  have looked like co-folding and docking disagreeing.
- Whole-molecule RMSD is dominated by the triphosphate in every case
  (3.20-6.77 A against adenine's 0.46-2.91). The receptor PDBQT has no Mg2+, so
  there is nothing to chelate. Judge adenine first; this is why the moiety split
  exists.
- SBK2 agrees best (adenine 0.46, ranked first), consistent with its being the
  best model by pocket pLDDT (89.8). PDIK1L's ensemble is the most scattered -
  its nine poses span 1.02-7.13 A on adenine - consistent with its being the
  weakest target on both pocket-detection methods.
- Headline for the report: **comparable sampling accuracy, very different ability
  to identify the right answer.** Co-folding gets there in one shot; docking gets
  there too but cannot tell you which of its nine answers it is.
- This is also why the screen's ranking must not be trusted on score alone, and
  why the focused re-dock of hits (pipeline step 6) matters.

### RMSD conventions - two corrections, each of which moved the numbers

- **Use in-place RMSD (`CalcRMS`), not `GetBestRMS`.** An earlier note here
  specified `AllChem.GetBestRMS`. Both are symmetry-aware, but `GetBestRMS`
  *aligns* the probe onto the reference before measuring, which deletes exactly
  the placement error a docking RMSD exists to report - a pose in the wrong
  subsite can score well. `ligand_rmsd.rmsd_in_place` measures in place. The
  aligned value is reported alongside, because the gap is diagnostic: large
  in-place with small aligned means the conformer is right and the placement
  wrong.
- **Match with generic bond orders, or the phosphate symmetry is missed.** A
  plain substructure match respects bond orders and so refuses to swap a
  phosphate `=O` with an `-OH`, though a phosphate's terminal oxygens are
  equivalent by resonance. Measured that way the CDK2 co-fold reads **1.17 A**
  against 1HCK instead of 0.39, all of it in the triphosphate. Use
  `Chem.AdjustQueryProperties` with `makeBondsGeneric = True`; it recovers
  exactly the 24 permutations `validate_cdk2_1hck.py` enumerates by hand and
  reproduces its numbers to the decimal. That agreement between two independent
  implementations is the only reason the bug was caught - without it every RMSD
  here would have been ~0.8 A too high, uniformly, and entirely plausible.

### Reproducing the docking

`vina --seed 42` is reproducible only for a fixed binary version **and** a fixed
thread count - Vina splits the search across CPUs. Do not dock some targets on
one machine and the rest elsewhere: the control only licenses reading the four
targets if all five were measured identically. Each dock is ~14 min at
exhaustiveness 32 here (Vina 1.2.5, 9 poses). The Enamine screen is the step
that wants parallel or cloud compute, and the same one-environment rule applies.

The original recipe, for reference. Positive control, run before any screening:

```bash
vina --receptor <tag>.pdbqt --ligand <tag>_ATP_ref.pdbqt --config <tag>.box.txt \
     --exhaustiveness 32 --num_modes 9 --seed 42 --out <tag>_ATP_redock.pdbqt
```

Score with `meeko.PDBQTMolecule` + `RDKitMolCreate` - note Meeko returns one
molecule carrying every pose as a conformer, not one molecule per pose - then
measure in place as described above. (This line originally said
`AllChem.GetBestRMS`; see the correction above for why that is wrong here.)

**How to read the control.** Judge the adenine and ribose first. The receptor
PDBQT has no Mg2+, so the triphosphate has nothing to chelate and splays out,
inflating whole-molecule RMSD even when the binding mode is right. Adenine
correctly on the hinge = pass. Also: Vina has no electrostatic term, so its
*score* for a 4-minus-charged ligand like ATP is meaningless. The control tests
geometry, not affinity.

The co-folded pose vs the Vina pose is the docking-vs-co-folding comparison.

## Seed consistency of the co-folded pose

**Measured (2026-12-11)**, `scripts/seed_consistency.py` ->
`results/seed_consistency.csv`. `af3_qc.py` judged only `model_0`, which then
does two load-bearing jobs: it is the reference the docking comparison is
measured against, *and* via `--box_enveloping` it defines every docking box.
Both rested on one seed until this was checked.

Each seed is superposed on `model_0` over the pocket CA atoms (the same 4.5 A
cut used everywhere) and its ATP carried into `model_0`'s frame, then measured
with `ligand_rmsd.rmsd_in_place` so the numbers are comparable to every other
RMSD here.

Worst RMSD against `model_0` across seeds 1-4:

| Symbol | adenine max | adenine mean | triphosphate max | pocket CA max |
|---|---|---|---|---|
| TSSK6 | 0.53 | 0.23 | **3.32** | 0.95 |
| CDK20 | 0.26 | 0.17 | 2.69 | 0.53 |
| PDIK1L | 0.48 | 0.38 | 2.05 | 0.20 |
| SBK2 | 0.15 | 0.10 | 0.72 | 0.26 |
| CDK2 (benchmark) | 0.19 | 0.08 | 0.14 | 0.19 |

- **The adenine pose is reproducible everywhere (<= 0.53 A), so `model_0` is not
  a lucky draw** and both the comparison reference and the box are safe.
- **The triphosphate is not** - up to 3.32 A on TSSK6. This is an *independent*
  reason to judge adenine first, on top of the missing-Mg2+ argument that
  applies to docking: here Mg2+ **is** present in the AF3 models and the
  triphosphate still wanders, so it is intrinsically the uncertain part rather
  than an artifact of receptor prep.
- This measures **agreement between seeds, not accuracy**. All five could be
  wrong the same way - the same logic as method agreement in
  `docking_vs_cofolding.py`. The CDK2 row is the only one with a crystal behind
  it, and it is the tightest of the five.

## Ligand PDBQT conversion

**Measured (2026-12-11)**, `scripts/prepare_screen_pdbqt.py` ->
`results/screen_pdbqt_prep.csv`, writing
`data/enamine/screen_pdbqt/<SYMBOL>/<catalog_id>.pdbqt` (gitignored, 43 MB).

**All 10,694 converted, zero failures**, via Meeko's Python API
(`MoleculePreparation` + `PDBQTWriterLegacy`) rather than the CLI, so a failure
is attributable to a compound.

- **One conversion serves all five targets.** The per-target sets differ only by
  a heavy-atom cap and are therefore nested; TSSK6's (cap 57) is a strict
  superset of the other four, which the script verifies before converting rather
  than assuming.
- **`has_pdbqt` exists for the same reason as `has_3d`.** This is the third
  stage where "you can only dock what was actually built" applies. The column is
  kept separate so the funnel reports chemistry, 3D availability and PDBQT
  conversion as three different things.
- Hydrogens come from the shards (built explicit for MMFF94), so nothing is
  re-protonated and the docked molecule is exactly what `chosen_smiles` records.

## PRODIGY-LIG

**Measured (2026-12-11)**, `scripts/prodigy_lig_validation.py` ->
`results/prodigy_lig_validation.csv`. prodigy-lig 1.1.4 via `uv add`; it needs
only numpy and biopython. Invocation is `prodigy_lig -c A B:ATP -i <complex.pdb>`
with the protein as chain A and ATP as chain B.

Run on five CDK2-ATP complexes that differ only in the ATP pose:

| complex | pose error vs crystal | predicted dG | Kd |
|---|---|---|---|
| crystal (1HCK) | 0 | -6.28 | 25 uM |
| cofold | 0.39 A | -6.08 | 35 uM |
| vina_best (rank 7/9) | 0.42 A | -6.17 | 30 uM |
| vina_best_adenine (rank 4/9) | 1.97 A | -6.16 | 30 uM |
| vina_top (rank 1/9) | 2.42 A | -6.17 | 30 uM |

- **It is pose-insensitive: 0.20 kcal/mol across every pose, and `vina_top` vs
  `vina_best` differ by 0.00 despite being 2.4 A apart.** PRODIGY-LIG
  *characterises* a complex; it cannot rank poses and **does not rescue Vina's
  ranking failure**. Judge geometry first, then affinity. This is consistent
  with what it is - a contacts-based predictor meant for a correct complex.
- **There is no matched experimental value and the script does not pretend
  otherwise.** 1HCK is monomeric, cyclin-free, unphosphorylated CDK2; the
  literature ATP affinities are for the CDK2-cyclin A complex measured with a
  mant-ATP probe (~1.3 uM fast equilibrium, ~48 nM overall). Different protein
  state, different ligand. Report pose agreement, not accuracy.
- The contacts-only model is used; the electrostatics variant wants a HADDOCK
  energy this project has no equivalent for. ATP is 4-minus, so this is the same
  blind spot that makes Vina's score meaningless for it - a cofactor is close to
  the worst case for both.
- Mg2+ and waters are stripped from **all** complexes including the crystal, so
  the comparison is about the pose and not about which structure kept its ion.
- 25-35 uM is the right order for ATP on a cyclin-free monomeric kinase, and
  weaker than the cyclin-bound figures as it should be. That is a plausibility
  check on the magnitude, not a validation.

## Boltz-2 re-scoring of the screen hits

**Measured (2026-12-14)**, `scripts/boltz_vina_comparison.py` ->
`results/boltz_vina_comparison.csv`, figures `fig10`-`fig12`. Boltz-2 (the
`boltz2` model, `--use_potentials`, 5 affinity samples, seed 42) was co-folded
with each of the **top 1% of the TSSK6 screen: 107 compounds**, run on a second
machine; `scripts/run_boltz.sh` holds the exact invocation. The screen itself
finished at exhaustiveness 8, 3 modes - `results/screen_TSSK6_results/`.

**This is a method comparison, not a validation.** TSSK6 has no crystal, so
neither method has ground truth and nothing here says which is right - the same
framing as `docking_vs_cofolding.py`, for the same reason. Three separable
findings, which come apart in the data:

| question | measure | answer |
|---|---|---|
| same pocket? | Jaccard 4 A | **yes** - median 0.38, 9 of 16 residues |
| same pose? | RMSD, Vina best of 3 | **no** - 1/107 within 2 A, median 5.9 A |
| same ranking? | Spearman | **no** - rho -0.11, p = 0.26 |
| binder at all? | Boltz binary prob | **no** - max 0.34, median 0.11, bar 0.5 |
| pose confident? | ligand ipTM | **yes** - median 0.92 |

The one compound where they agree is **Z1872877364** (`ligand_106`): RMSD
**1.94 A**, Jaccard **0.714** (15 of 17 residues), centroid 1.02 A - best of the
107 on both - and **Vina rank 106 of 10,694**, second from last in the
shortlist. Vina -9.856, Boltz pIC50 5.31 (~4.9 uM) but binder probability
**0.110**, ligand ipTM 0.944, Ala93 N-H 3.01 A but Glu91 C=O 3.83 A, and no
unassigned stereocentre, so it is nameable without a `--stereo all` re-dock. It
is labelled in `fig12`. **It is the best-supported pose, not a hit** - and the
fact that it sits at the bottom of the score ranking is the CDK2 control's
lesson showing up again without a crystal to see it with.

- **Boltz is confident about the pose and unconvinced about the binding.** ipTM
  0.92 median against a binder probability that never reaches 0.34. Report both;
  either alone misleads.
- **The ranking null is range-restricted and must be quoted that way.** The 107
  span 1.16 kcal/mol of Vina score, inside Vina's own error. It shows Vina's
  ordering *within the shortlist* carries nothing Boltz recognises, not that the
  methods disagree in general.
- **Boltz's affinity tracks ligand size** (rho +0.30 on heavy atoms, p = 0.002)
  where Vina's score does not (-0.05). Hence `le_boltz` / `le_vina` in the CSV.
  **Do not quote the rho between those two efficiency columns as agreement**: at
  +0.57 it looks like a result and is mostly their shared 1/heavy-atom
  denominator.
- **Correlate on pIC50, the plotted quantity.** Boltz reports log10(IC50 / uM),
  so `pIC50 = 6 - affinity_pred_value` and rho against the raw value carries the
  opposite sign to the trend a reader sees. This produced one wrong figure
  label before it was caught by looking at the render.

### Conventions this stage added

- **Two superposition frames, ligand measured in the pocket frame**, as
  `validate_cdk2_1hck.py` sets out. It matters here: global CA RMSD runs
  0.61-**7.32** A across the 107 (two models sit badly out, one of them a top
  affinity hit), while the pocket frame - the 27 CA within 4.5 A of the
  co-folded ATP, defined once and not per compound - runs 0.36-**2.83** A at the
  same median of 0.80.
- **Boltz numbering is UniProt numbering, and is asserted residue by residue.**
  Boltz was given full-length TSSK6 (1-273) while Vina docked the trimmed apo
  receptor (2-267), so the fit runs over shared residues only.
- **The geometry reproduces the earlier notebook exactly** - centroid distances
  2.01/6.14/6.60/4.06/2.70 and Jaccard 0.591/0.240/0.273/0.400/0.609 for the
  first five - from an independent implementation (gemmi + residue numbers vs
  Bio.PDB + sequence alignment). Same cross-check that caught the RMSD bug.
- `ligand_rmsd.rmsd_in_place` now takes an optional `parts`; pass `parts={}` for
  a drug-like ligand. `moieties` is exact for ATP by construction and refuses
  anything it cannot split into adenine / ribose / triphosphate.
- **Rebuild the co-folded ligand through XYZ, not a hand-built PDB block.** PDB
  is fixed-column; an off-by-one in the residue-name field yields a molecule
  with *zero atoms* and the failure only surfaces later as a failed substructure
  match. `rdDetermineBonds.DetermineConnectivity` plus
  `AssignBondOrdersFromTemplate`, then copy H counts and formal charges back
  from the template or an aromatic `[nH]` loses its hydrogen and will not
  kekulize. All 107 round-trip to their exact input SMILES, stereochemistry
  included - which is the check below.

### The hinge, and the stereochemistry caveat

- **Only 50 of 107 Boltz poses make the Ala93 NH contact, 5 make the Glu91 C=O
  contact, and 3 make both** (3.5 A, the `af3_qc.py` cut). For a library Enamine
  pre-selected as hinge binders this is a weak result and belongs on the poster.
  A pose that misses the hinge is a pose to distrust whatever either score says.
- **`--use_potentials` does not resolve undefined stereochemistry - it enforces
  what it was given.** 35 of the 107 have an unassigned centre in the vendor
  record, and the Boltz input SMILES carry the *same* arbitrary configuration
  RDKit chose at prep time, fully specified with explicit `[C@@H]`/`[C@H]`. So
  Boltz had nothing to resolve, and its chirality potential held that choice in
  place. Verified rather than argued: reading the configuration back off all 107
  predicted structures with `AssignStereochemistryFrom3D` reproduces the input
  SMILES exactly, every time (`stereo_matches_input`). **Those 35 still need a
  `--stereo all` re-dock before any one of them is nameable.**

## Poster figures and the report

`REPORT.md` at the repo root is the written-up project. Every figure it embeds
lives in `results/figures/poster_figures/`, which has its own README explaining
how each is regenerated.

`scripts/make_figures.py` -> `results/figures/` (tracked), fourteen PNGs plus
`pml/` render scripts. **`results/figures/README.md` explains what every image
is for** and which CSVs it comes from; keep it current when figures change.

- Every figure is built from committed CSVs, so it cannot drift from the audit
  trail. Nothing is hard-coded except the selection-funnel stage counts, which
  live in prose rather than in one CSV.
- Colour follows the entity: each symbol keeps one colour across all figures,
  and **CDK2 is neutral grey everywhere** because it is a control, not a fifth
  target.
- `fig05_search_vs_ranking.png` is the headline: every target has a correct pose
  in its ensemble, only three of five have it ranked first. **Its sixth row is
  the crystal-receptor arm** (stage 12c, exhaustiveness 32), drawn under CDK2's
  own model-receptor row, so the failure and its control sit in one frame. It is
  read from `crystal_receptor_control.csv` if that file is present and the
  figure falls back to five rows if it is not.
- **PyMOL is not installed, but ChimeraX is** (`/usr/bin/chimerax`), so the 3D
  panels are rendered rather than shipped as scripts. The `.pml` files are kept
  but superseded. Two steps, in order:
  `scripts/export_poster_structures.py` writes
  `results/figures/poster_figures/structures/`, then
  `chimerax --offscreen --exit <file>.cxc` from inside `chimerax/`.
- **`camera ortho` crashes offscreen rendering** on this build
  (`OffScreenRenderingContext` has no `stereo`). Do not add it back.
- **ChimeraX has no `define` for named selections.** `define` is only
  `define centroid` / `axis` / `plane`; a named atom spec would be `name`, and
  `hide` takes `atoms` / `cartoons` / `surfaces` / `models`, never `stick`
  (that is a `style` value). Both mistakes shipped in panel 4's first version,
  which had been written without a ChimeraX to run it on. **A `.cxc` written
  blind must stay inside the command vocabulary the already-rendered panels
  use** - clip, close, color, delete, graphics, hbonds, hide, label, lighting,
  open, save, select, set, show, size, style, surface, transparency, view -
  and in their argument forms. Spell a residue list out in every command
  rather than naming it: repetition is cheaper than an untested construct when
  the render happens on someone else's machine. Hex colours (`#257de0`) and
  `hide H` are proven; `camera` is not.
- **Neither overlay panel superposes anything in the viewer.** Both open files a
  script already placed in a common frame *while measuring the agreement*;
  re-fitting in ChimeraX would flatter the result.
  `export_poster_structures.py` re-measures its own output and **refuses to
  write it** if the RMSD disagrees with the CSV by more than 0.01 A, so the
  picture and the table cannot drift apart.
- The first version of every structural panel was wrong in the same way: zoomed
  out to the whole protein, labels colliding, and in the benchmark panel the two
  ATP copies drawn opaque so a 0.39 A agreement looked like one molecule. Draw
  the reference translucent and the model solid inside it.
- Two figures were rebuilt after being looked at, and both lessons generalise:
  a line chart over *pose rank* was replaced by a dot plot (rank has no
  continuity for a line to carry), and a three-metric comparison for the target
  choice was replaced by a scorecard **because it showed TSSK6 winning none of
  the three** - the case is "fails nothing", not "best at each". Render figures
  and look at them before trusting them.

## Virtual screen

`scripts/run_screen.py` (the screen) and `scripts/pack_screen_inputs.py` (move
the inputs to another machine). Written to run unattended on a second machine
while that machine stays usable.

On a second machine the full sequence is **clone, unpack, sync, install Vina,
run** - the unpack is the step that gets forgotten, because a clone has the
scripts but none of the data:

```bash
git clone <repo> && cd sbdd-final
tar xzf screen_inputs_TSSK6.tar.gz        # REQUIRED: inputs are gitignored
uv sync
uv run python scripts/run_screen.py --target TSSK6 --dry-run           # check inputs
uv run python scripts/run_screen.py --target TSSK6 --limit 1 --jobs 1  # time it
nohup uv run python scripts/run_screen.py --target TSSK6 --reserve 4 --nice 15 \
    > results/screen_TSSK6.log 2>&1 &                                  # the real run
```

To size a run on an unfamiliar machine: `--limit 1 --jobs 1` gives clean
single-core time with no contention between workers, then
`hours = seconds * 10694 / 3600 / workers`. One ligand is noisy - the four timed
here spanned 61-88 s - so `--limit 8 --jobs 1` buys a steadier number. Neither
is wasted: the results are written and the full run skips those ligands later.

**Windows works, with two differences the script handles.** There is no
`os.nice` on Windows and `preexec_fn` is not supported there at all, so an
early version silently ran every worker at normal priority - the one thing
`--nice` exists to prevent. The nice value is now mapped onto a Windows
priority class instead (BELOW_NORMAL, or IDLE at `--nice 15`+), and core
counting falls back to `os.cpu_count()` since there is no affinity-mask
equivalent. `nohup` does not exist on Windows either; use
`Start-Process -NoNewWindow` with `-RedirectStandardOutput`. Vina ships a
Windows binary and `shutil.which` finds `vina.exe` via PATHEXT. The startup
banner prints which priority mechanism is actually in use, so a silent
no-op cannot recur.

**`--nice` runs backwards from the intuition, and this gets asked.** Higher nice
means **lower** priority (-20 highest, +19 lowest), so a *high* `--nice` is what
keeps the machine usable - the docking yields to everything else. The default is
**10**, not 0. Negative values would raise priority but need root. `--reserve`
is the intuitive direction: higher leaves more cores free.

**There is no GPU path for Vina, and MPS in particular does not apply.**
`vina --help` on 1.2.5 exposes no device flag; its only parallelism is `--cpu`,
which is CPU threads. MPS is Apple's machine-learning backend and nothing in
Vina can use it. The GPU forks are all third-party and none is a safe bet:
Vina-GPU is OpenCL and its own repository says macOS is not recommended and not
fully tested (Apple deprecated OpenCL for Metal), Uni-Dock is CUDA-only so
NVIDIA-only, and VinaMetal is an unaffiliated Metal project this project has not
assessed. **Do not go looking for a GPU option again** - at ~222 core-hours for
TSSK6 the screen does not need one.

What *does* differ by platform is core counting, which the script detects:

- **Apple Silicon has performance and efficiency cores.** The E-cores are much
  slower, so filling the pool from `hw.logicalcpu` would leave the run paced by
  its slowest workers. On arm64 macOS the pool is sized from
  `hw.perflevel0.logicalcpu` (P-cores only).
- **Linux** sizes from `os.sched_getaffinity`, not `os.cpu_count`, so cgroup and
  `taskset` limits are respected.
- `--jobs` overrides either.

Design points that matter:

- **`--cpu 1` per ligand makes the screen reproducible across machines.** Vina's
  `--seed` only reproduces for a fixed binary version *and* a fixed thread
  count; the earlier 4-core runs in this project are therefore reproducible only
  on this machine, while the screen is reproducible anywhere the same Vina
  version is installed. The script writes a `.meta` file pinning the version and
  **refuses to append results from a different one**.
- **`--reserve 2` and `nice +10` keep the machine usable.** Two cores are left
  free by default.
- **Resumable.** Results are appended and flushed per ligand, SIGINT/SIGTERM let
  the in-flight ligands finish, and a re-run skips everything already marked
  `ok`. Failed ligands are retried rather than silently inherited.
- **The inputs are gitignored**, so a clone on the other machine has the scripts
  but no data. `pack_screen_inputs.py` builds a 5.4 MB archive (10,694 ligands +
  receptor + box + instructions) to unpack at the repo root there. It
  deliberately excludes the Enamine library and the 3D shards: they are the
  account-gated vendor files and are not needed to dock.
- Raw poses (`results/screen_*_poses/`), the log, the `.meta` and the transfer
  archive are gitignored; **the results CSV is tracked**, because that is the
  finding.

Reading the output: rank with the caveat the CDK2 control established - Vina's
score alone is not a reliable ordering, so the top of the list is a shortlist
for the focused re-dock, not a ranking to believe.

## Environment gotchas

- **NumPy 2 removed `ndarray.ptp`.** Use `np.ptp(arr, axis=0)`.
- gemmi: no `Chain.remove_residue`. Use `Structure.remove_ligands_and_waters()`.
- The `vina` PyPI package needs compilation and usually fails. Use the static
  binary from the AutoDock Vina GitHub releases, or conda-forge.
- MDPI, Wiley and ChEMBL's REST API block scripted access from some networks.
- AlphaFold Server has a daily job limit — check it before submitting a batch.
- **Meeko's `TORSDOF` is not the filter's `RotBonds`.** The library filter caps
  RDKit `NumRotatableBonds` at 8, but Meeko counts the torsions Vina will
  actually sample and reaches **10** for 103 of 10,694 compounds (1.0%). The
  medians agree at 5, so cost estimates are unaffected - but do not claim the
  search space is capped at 8 torsions.
- **Never match the kinase symbols by prefix.** `CDK2` is a prefix of `CDK20`,
  and both are in the queue; see the warning under the approved-queue table.

## Pocket detection

Input method **Custom structure** (not "AlphaFold structure", which fetches from
AFDB by UniProt ID). Upload the apo PDB. Restrict to chains: `A`. Model:
**AlphaFold model with conservation**, and conservation adds orthogonal
evidence, since a kinase ATP site is the most conserved surface on the protein.
It is slower because it builds an MSA.

**Why the AlphaFold model, stated correctly.** An earlier note here claimed the
AlphaFold predictor "interprets the B-factor column as pLDDT". It does not.
`config/alphafold.groovy` is the default config with the `bfactor` feature
*removed* — `features = ["chem","volsite","protrusion"]`. The default model was
trained with crystallographic B-factors as a feature; an AF3 file carries pLDDT
in that column, where high means confident rather than mobile, so the feature
would be read backwards. The AlphaFold model drops it instead of reinterpreting
it. Use the AlphaFold config for predicted structures because the feature is
absent, not because it is remapped.

Success criterion: the top-ranked pocket overlaps the co-folded ATP position and
the catalytic residues. If a surface groove outranks it, suspect a disordered
region creating a false pocket.

### What pocket detection is actually for here

The co-folded ATP already defines the docking box (`--box_enveloping`), so pocket
detection is **not** needed to dock. Its value is as an unbiased check: does a
method that never saw the ligand rank the ATP site first? Say that in the report
rather than implying the box came from the prediction.

Three free tools, chosen 2026-12-10:

| Tool | Use | Access |
|---|---|---|
| **P2Rank** CLI | primary; same engine as PrankWeb, local so it is scriptable and citable by version | `github.com/rdk/p2rank`, Java 17+ — **pin 2.5.1**, since the README documents 2.6 but only an alpha exists |
| **fpocket** | orthogonal check; geometric (alpha spheres), not ML | open source, apt/conda |
| ~~DoGSiteScorer~~ | **dropped by decision 2026-12-11, not wanted** - fpocket's Druggability Score already supplies the 0-1 number | — |

Agreement across a geometric, an ML and a druggability method is a far stronger
claim than PrankWeb alone. Use the web server at `prankweb.cz` (now version 4)
only if the conservation feature is wanted, which the CLI needs extra setup for.

### Measured (2026-12-10): P2Rank

`scripts/pocket_detection.py` → `results/pocket_detection.csv`. P2Rank **2.5.1**
(pinned; 2.6 is documented but only an alpha exists), config `alphafold`, run
locally on Java 21, raw output in `results/p2rank/<SYMBOL>/`. Install lives in
`tools/`, which is gitignored — re-download and the version is recorded here and
in each run's `params.txt`.

```bash
tools/p2rank-2.5.1/p2rank_2.5.1/prank predict \
    -f data/prepared/<SYMBOL>_apo.pdb -c alphafold -o results/p2rank/<SYMBOL>
```

| Symbol | pockets | ATP pocket rank | recall | score | prob | centre→ATP | margin |
|---|---|---|---|---|---|---|---|
| TSSK6 | 5 | **1** | 0.87 | 22.58 | 0.829 | 2.5 A | 5.7x |
| CDK20 | 4 | **1** | 0.85 | 18.92 | 0.763 | 2.7 A | 10.1x |
| PDIK1L | 5 | **1** | 0.75 | 14.63 | 0.646 | 2.7 A | 1.7x |
| SBK2 | 5 | **1** | 0.84 | 20.41 | 0.793 | 2.7 A | 5.2x |
| CDK2 | 7 | **1** | **1.00** | 23.66 | 0.844 | 2.4 A | 10.0x |

**All five rank the ATP site first.** The benchmark recovers the ATP-contact set
perfectly (recall 1.00), which validates the scoring as well as the prediction.

- `recall` is the fraction of apo residues within 4.5 A of the co-folded ATP that
  the pocket recovers — the primary measure. Centre-to-ATP distance is secondary:
  a pocket centre is a centroid of surface points and ATP is elongated, so 2.5 A
  is a hit, not a miss.
- **Report the margin, not just the rank.** PDIK1L is ranked first by 1.7x where
  CDK20 and CDK2 lead by 10x, and it has the lowest recall and probability. Still
  a pass, but the weakest of the five, and worth saying so rather than reporting
  five uniform successes.
- Score the pockets by building each path from the **exact** symbol. A glob on
  `CDK2*` picks up CDK20.
- Say in the report that the box came from the co-folded ATP and that detection
  is an independent check. Detection was run on the apo receptor with no ligand
  in the input, which is what makes the check unbiased.

### Measured (2026-12-11): fpocket

fpocket **4.2.2**, built from source — it is not packaged for Ubuntu 24.04.
Source in `tools/fpocket-src`, binaries in its `bin/` (no `make install`, so no
root). Needs `libnetcdf` and `libstdc++`, both already present. fpocket writes
its output directory beside its input, hence the copy into `results/fpocket/`:

```bash
cd tools/fpocket-src && make -j4          # binaries land in bin/
cp data/prepared/<SYMBOL>_apo.pdb results/fpocket/
tools/fpocket-src/bin/fpocket -f results/fpocket/<SYMBOL>_apo.pdb
```

| Symbol | pockets | rank by drug. | rank by its Score | recall | drug. | best other drug. | centre→ATP |
|---|---|---|---|---|---|---|---|
| TSSK6 | 19 | **1** | 19 | 1.00 | 0.295 | 0.014 | 2.2 A |
| CDK20 | 24 | **1** | 2 | 0.85 | 0.537 | 0.007 | 2.5 A |
| PDIK1L | 25 | 3 | 20 | 0.90 | 0.043 | 0.633 | 1.9 A |
| SBK2 | 22 | 4 | 22 | 0.92 | 0.094 | 0.501 | 3.0 A |
| CDK2 | 24 | **1** | 2 | 0.96 | 0.577 | 0.212 | **0.6 A** |

**Separate "locates it" from "ranks it first" — fpocket does the first much
better than the second.** It finds the ATP site in all five (recall 0.85-1.00,
centre 0.6-3.0 A, and for CDK2 its centre is closer than P2Rank's), but ranks it
first in only 3 of 5.

- **fpocket's pocket numbering is its default `Score` order, which is not a
  druggability ranking.** Ranked that way the ATP site comes 19th, 2nd, 20th,
  22nd, 2nd — near-useless. Ranked by **Druggability Score**, which fpocket's
  own documentation points to for drug targets, it is 1st in TSSK6, CDK20 and
  the CDK2 benchmark. Report which ranking is being used; the gap between the
  two columns is itself the finding.
- **Never take a ratio margin on fpocket's `Score`: it is signed and goes
  negative** (-0.20, -0.06, -0.37 here), so a ratio of it is meaningless. The
  script reports the ATP pocket's measure and the best competing pocket's
  measure instead. An earlier version divided the two and produced nonsense.
- **The "false pocket from a disordered region" explanation was tested and does
  not hold.** The pockets that outrank ATP in PDIK1L and SBK2 are well-modelled:
  mean pLDDT 89.5 and 95.2, minima 76.9 and 86.0. They are real surface
  cavities in the C-lobe, not prediction artifacts. Do not reach for that
  heuristic here without checking it.
- *Uncertain, offered as a hypothesis and not a conclusion:* fpocket's
  druggability favours small enclosed cavities, and in each case the rival is
  a third to a half the size of the ATP pocket (13-16 residues against 30-35)
  while an apo kinase ATP cleft is open and solvent-exposed with the hinge
  empty. The same small-cavity rival appears for CDK2 (pocket 15, 0.212); CDK2
  wins only because its own ATP cleft scores 0.577. The pattern is uniform
  across targets, which is what a method bias looks like, but this has not been
  tested and should not be asserted in the report.

### Consensus across the two methods

- Both rank the ATP site first: **3/5** — TSSK6, CDK20, CDK2.
- Both locate it at recall >= 0.8: **4/5**; PDIK1L misses only on P2Rank's 0.75.
- **PDIK1L is independently the weakest on both methods**, which is the most
  useful thing the second opinion bought. P2Rank: lowest recall 0.75, lowest
  probability 0.646, thinnest margin 1.7x. fpocket: druggability 0.043 against a
  rival's 0.633. Two unrelated algorithms agreeing on which target is weakest is
  worth more than either verdict alone.
- And there is a structural reason, which the QC metric could not see: PDIK1L has
  **four residues at pLDDT 44-54 within 6.0-7.5 A of the co-folded ATP**
  (Phe214, Thr217, Ala218, Cys219 — part of the internal 198-220 low-confidence
  loop, which is not a terminus and so was correctly not trimmed). They sit
  *outside* the 4.5 A pocket cut, so its pocket pLDDT of 87.1 looks clean while
  the pocket rim is not. CDK2 has zero sub-70 residues within 8 A; CDK20 has six
  but all mild (61-68); SBK2 one (Tyr73, 65). Treat PDIK1L's docking results
  with more caution than the other three and say why.

### Nothing outstanding

**DoGSiteScorer was dropped by decision (2026-12-11) and should not be
resurrected.** It was only ever a third opinion: fpocket's Druggability Score
already supplies the 0-1 druggability number that was the reason for wanting
it, and it has no CLI, so running it would mean manually uploading unpublished
predicted structures to a third party.

## Writing style for this repo

Short scripts that write a CSV to `results/` and print the table. One script per
selection step so the report can cite each stage. Avoid absolute paths: anchor
to the repo root by walking up to `pyproject.toml`, or rely on the notebook-root
setting.
