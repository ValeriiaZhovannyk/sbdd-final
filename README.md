# Structure-based drug design against an understudied human kinase

Course project (Structure-Based Drug Design, KSE). A full SBDD pipeline run
against a human protein kinase that has **no experimental structure of its
kinase domain**: target selection from Pharos, AlphaFold3 co-folding with
ATP + Mg<sup>2+</sup>, pocket detection, a virtual screen of an Enamine subset
with AutoDock Vina, Boltz-2 co-folding re-scoring of the best compounds, and
affinity characterisation with PRODIGY-LIG.

**The pipeline is complete.** `REPORT.md` is the written-up result; the figures
it uses are collected in `results/figures/poster_figures/`.

The deliverable is a **poster**. (Course Report topic #2, "Docking vs.
Co-folding", was submitted separately and is closed; the docking-vs-co-folding
comparison below is kept because it is a result worth showing, not because that
report needs it.)

---

## Pipeline

| # | Stage | Tool | Status |
|---|---|---|---|
| 0 | Target list | Pharos / IDG | done |
| 1 | Structure & size filter | UniProt REST | done |
| 2 | Catalytic competence | motif scan vs UniProt annotations | done |
| 3 | Tiering & redundancy | pairwise alignment vs solved kinases | done |
| 4 | Pre-AF3 sanity check | AlphaFold DB pLDDT | done |
| 5 | Biology triage | manual curation vs `biology-filter.md` | done |
| 6 | Structure prediction | AlphaFold3 + ATP + Mg<sup>2+</sup> | done, 5 jobs |
| 7 | Model QC | pocket pLDDT, ligand ipTM, clashes | done |
| 7b | Benchmark validation | CDK2 model vs PDB 1HCK | done — ATP RMSD **0.39 Å** |
| 8 | Receptor/ligand prep | gemmi + RDKit, then Meeko | done |
| 9 | Pocket detection | P2Rank 2.5.1 + fpocket 4.2.2 | done (DoGSiteScorer dropped, not wanted) |
| 10 | Ligand library | Enamine hinge binders, 24,000 | prepared & filtered |
| 11 | ATP redock control | AutoDock Vina 1.2.5 | done — see "Docking" |
| 12 | Docking vs co-folding | Vina vs AF3 | done — see "Docking" |
| 12b | Seed consistency | co-folded ATP across 5 AF3 seeds | done — adenine ≤ **0.53 Å** |
| 12c | Ligand PDBQT | Meeko, per-compound | done — **10,694**, zero failures |
| 13 | Virtual screen | AutoDock Vina 1.2.5, padding-8 box | **done** — 10,694 ligands, 114.9 core-hours |
| 14 | Boltz-2 re-scoring | Boltz-2 co-folding + affinity, top 1% | **done** — 107 compounds, see "Boltz-2 re-scoring" |
| 15 | Affinity | PRODIGY-LIG 1.1.4 | method validated — pose-insensitive, cannot rank |
| 16 | Poster figures | matplotlib + ChimeraX scripts | done — `results/figures/`, 12 plots + 4 panels |
| 17 | Report | `REPORT.md` | **done** |
| — | Focused re-dock of hits | Vina exh. 32–64, `--stereo all` | **not done** — see "What is left" |

Stage 7b is not in the original plan: every target was selected for having **no**
experimental structure, so a benchmark with a crystal had to be added or nothing
downstream could be checked against anything. See "Why there is a benchmark job".

## The target: TSSK6

Of the four candidates, **TSSK6 is the top-ranked pick** — and the argument is
not that it wins any single metric. SBK2 models better (pocket pLDDT 89.8) and
CDK20 scores more druggable (fpocket 0.537). TSSK6 is the only one that **fails
nothing**: tier-1 biology with inhibition as the therapeutic goal, testis-restricted
expression so no disease-state safety burden, the ATP site ranked first by both
pocket methods, Vina's top-scored pose correct at 0.99 Å, nothing trimmed near
the ligand, and pocket pLDDT 86.0. SBK2 and PDIK1L are tier 2 with unclear
directionality; CDK20 fails the docking rank test and needed a trim that removed
two residues contacting the ligand.

CDK20 is the clear second and has the better disease story (hepatocellular
carcinoma, the best in vivo evidence of any candidate). Choosing it instead is
defensible — all three of its caveats are statable — and is a presentational
call rather than an evidential one.

See `results/figures/fig09_why_tssk6.png` for the scorecard.

## Figures and the report

**`REPORT.md`** at the repo root is the written-up project: aim, background,
methods, results, discussion and perspectives, with every figure embedded.

`results/figures/` holds fourteen matplotlib panels, each regenerated from the
committed CSVs by `scripts/make_figures.py`. **`results/figures/README.md`
explains the purpose of every image.** The headline is
`fig05_search_vs_ranking.png`: every target has a correct pose somewhere in
Vina's ensemble, but only three of five have it ranked first — and its bottom
row is the control on that reading, CDK2 re-docked into a receptor built from
the 1HCK crystal, where the top-scored pose comes in at 0.38 Å.

`results/figures/poster_figures/` collects everything the report uses — the
fourteen plots plus six **ChimeraX** structural panels rendered by four `.cxc`
scripts. Those are rendered from coordinate files written by
`scripts/export_poster_structures.py`:

```bash
uv run python scripts/export_poster_structures.py
cd results/figures/poster_figures/chimerax && for f in *.cxc; do chimerax --offscreen --exit "$f"; done
```

Neither overlay panel superposes anything in the viewer — both open files a
script already placed in a common frame while measuring the agreement, and
`export_poster_structures.py` refuses to write them if the re-measured RMSD
disagrees with `results/boltz_vina_comparison.csv` by more than 0.01 Å. See
`results/figures/poster_figures/README.md`.

The older `pml/` PyMOL scripts are kept but superseded by the ChimeraX panels.

`CLAUDE.md` carries the conventions and the lessons behind each stage — QC bars,
the trim rule, pocket-detection settings, the RMSD conventions and the
environment gotchas.

---

## Target selection

Every stage writes a CSV to `results/` so each step is citable in the report.

### Funnel

| Stage | Criterion | Remaining |
|---|---|---|
| 0 | Pharos: `Target Development Level ∈ {Tdark, Tbio}`, `IDG Family = Kinase`, human | **186** (170 Tbio, 16 Tdark) |
| 1a | UniProt entry still active | 184 (PRKY, NME2P1 deleted) |
| 1b | Is a **protein** kinase | 98 (86 metabolic/lipid/small-molecule kinases dropped) |
| 1c | No PDB entry covering the kinase domain | 69 (57 Tbio, **12 Tdark** — all 16 Tdark minus 2 deleted and 2 pseudogenes) |
| 1d | Has a usable kinase-domain annotation | 67 (FASTK has none, PLK5's is truncated to 1-65) |
| 2 | Intact ATP site (catalytically competent) | 39 |
| 3a | < 60% identity to any solved human kinase | **26** |
| 3b | Kinase domain ≤ 400 aa | 26 (cuts nothing — all 26 already qualify) |
| 4 | AlphaFold DB pLDDT ≥ 80 at ATP-site residues | 26 (eliminated none; 22 of 26 checkable) |
| 5 | Biology triage: tier 1 or 2 of `biology-filter.md` | **15** (11 dropped) |
| 6 | Queue selection: tier 1 in full, tier 2 only for Tdark whitespace | **4** targets (+ CDK2 benchmark = 5 jobs) |

The 26 are the ones in tier `A_submit` below.

Result: **26 structurally valid candidates → 15 biologically valid → 4 targets + 1
benchmark.** Stages 0-4 are mechanical and scripted; stage 5 is manual curation;
stage 6 is a deliberate choice about what to spend AF3 quota on, and is recorded
here rather than left implicit.

### Stage 6 — why 15 genes became 4 targets

**15 biologically valid genes was never 15 jobs.** Four of the tier-2 genes
(PSKH1, UHMK1, NIM1K, MOK) carry both a trimmed and a full-length construct, so
the 15 correspond to **19 possible AF3 jobs**. The approved queue is 5. The
reduction is a decision taken *after* the biology filter, not an output of it:

- **Tier 1 advances in full** — that is what the tier means. TSSK6 and CDK20,
  2 jobs.
- **Tier 2 is a conditional hold**, so nothing in it advances automatically. One
  exception is made deliberately: the **Tdark** candidates, because an
  understudied kinase with no structure is the point of the project, whereas
  every tier-2 Tbio gene already has literature. Three qualify — PDIK1L, SBK2
  and NRK.
- **NRK is excluded on three stated grounds**, not for convenience: 59.5%
  identity to MINK1, barely inside the 60% redundancy cut; the only `borderline`
  row in the AFDB pLDDT check (G-loop 67); and at 1582 aa the only candidate
  needing a trim, which would be unverified.
- **CDK2 is added as the benchmark**, and is not a drug target.

**2 tier-1 + 2 Tdark + 1 benchmark = 5 jobs, 4 actual targets.**

Two constraints shaped this as much as the biology did. AlphaFold Server enforces
a daily job limit, so 19 jobs was not free. And every job in the approved queue is
a **full-length single-domain construct** (`construct = full` in
`results/af3_jobs_biology.csv`), which means **no result downstream rests on a
trim decision** — a property NRK alone would have broken.

The 30-job tier-A queue (`results/af3_jobs_tierA.csv`,
`data/af3_inputs/alphafold_server_jobs_tierA.json`) is kept as the audit trail of
exactly what stages 5 and 6 removed.

### Stage 0 — Pharos export

Pharos query with two filters only: TDL in {Tdark, Tbio} and IDG Family =
Kinase. Earlier rounds used extra filters (PANTHER class, GO ATP binding,
glioblastoma disease association); those are **dropped**. The glioblastoma
framing in particular was abandoned — Open Targets records no glioblastoma
association for the genes it surfaced, so it was a filter, not a hypothesis.

`data/raw/pharos/tdark_tbio_kinases/query_results.csv`

### Stage 1 — Structure and size

**1b, protein kinase.** Pharos's "IDG Family = Kinase" includes metabolic and
small-molecule kinases (adenylate, phosphofructo-, nucleoside diphosphate,
glycerol, pantothenate, inositol, lipid kinases). A target is kept only if
UniProt gives it a `Protein kinase`, `Alpha-type protein kinase` or
`Histidine kinase` domain, or tags it `KW-0723` / `KW-0829`. Pseudokinases are
kept at this stage and judged in stage 2.

**1c, kinase-domain structure.** `n_pdb == 0` is the **wrong test**. OBSCN has 25
PDB entries and KALRN 13, all covering Ig / FN3 / DH / PH domains with nothing
on the kinase domain. Instead, each PDB cross-reference's chain ranges are
parsed from UniProt and an entry counts only if it covers **≥ 50%** of the
annotated kinase domain (`MIN_COV`).

> No Tdark kinase in the whole export has a kinase-domain structure.

**Size.** The old `length <= 600` cap on the whole chain is replaced by a cap on
the **kinase domain** (stage 3b), since the AF3 construct is the trimmed domain
anyway. The chain cap wrongly excluded three Tdark kinases: STKLD1, RPS6KC1, NRK.

### Stage 2 — Catalytic competence

Screens out pseudokinases by locating the catalytic machinery inside the
UniProt-annotated kinase domain and checking it against UniProt's annotated
residues.

An ATP site counts as intact when **all** of:

- a **catalytic-loop Asp** is present, and for curated entries it *is* UniProt's
  annotated `Active site`
- a **DFG-type Asp** follows it 10-45 residues downstream
- a **β3 Lys** or a **G-loop** is present, ≥ 50 / ≥ 60 residues upstream of the
  catalytic loop

Patterns (deliberately loose):

| Element | Pattern | Functional residue |
|---|---|---|
| G-loop | `G.G..[GASV]` | — |
| β3 Lys | `[VAILMYFCT]A[VILMACKG]K` | the K |
| catalytic loop | `[HYFWCNRKQ].D` | the D |
| DFG | `D[FLYWMIVC][GNASEKQD]` | the D |
| APE | `[AS][PLSVIA]E` | the E |

**Why the patterns are loose.** A naive `"HRD" in seq` test is worthless — it
hits by chance outside the domain and misses real variants. Position matters,
and so does leaving the middle residue free. Real catalytic loops in this set:

| Variant | Targets |
|---|---|
| HLD | MOS, TRIO, KALRN, SPEG, OBSCN, ANKK1 |
| HSD | AATK, LMTK2 |
| HAD | UHMK1 |
| YRD | SBK2 |
| LLD | PKDCC |
| HGD | STYK1, POMK, TRIB3 |

Likewise DFG is often not DFG: DFN (STK32C), DWG (CSNK2A3), DLE (PDIK1L,
KALRN), DLG (ACVR1C, AMHR2), DLN (LMTK2), DLD (PKDCC), DIK (OBSCN). And
`YAMK` / `YAIK` / `FAMK` / `LALK` replace VAIK routinely.

Two further rules learned the hard way:

- **Search the whole domain, not a window.** Searching each motif in a tight
  window after the previous one (`within=40`) false-negatives kinases with
  insertions. It wrongly called MOS, UHMK1, STYK1 and SBK2 inactive. SBK2 is the
  clearest case: the window scan locked onto a decoy HGD at 144 when the real
  catalytic Asp is at 183.
- **Spacing matters.** Without the ≥ 50 residue rule, a Lys *inside* the
  catalytic loop gets mistaken for the β3 Lys (ADCK5).
- **Missing annotation means "not curated", not "inactive"** — common for Tdark
  entries. Uncurated targets are judged on motifs alone and never rejected for
  lack of annotation.

### Stage 3 — Redundancy with solved structures

> "No PDB entry" is not the same as "no usable template".

Each candidate's kinase domain is locally aligned (BLOSUM62, Biopython
`PairwiseAligner`) against **all 355 human reviewed protein kinases that do have
a PDB entry**. `ident_to_solved` is the identity to the closest one. Cut at
**60%**.

This is the stage that changes the target choice. The highest-novelty Tdark hits
are retrogenes of solved kinases:

| Target | Pharos Novelty | Identity to closest solved |
|---|---|---|
| PDPK2P | — | **99.6%** PDPK1 |
| CSNK2A3 | 0.93 | **98.6%** CSNK2A1 |
| CSNK1A1L | 0.72 | **92.6%** CSNK1A1 |
| CDKL4 | 1.22 | 73.1% CDKL1 |

Pharos ranks these as the most novel targets in the entire export, and the
reason is circular: **a duplicated gene has no literature precisely because it
is a duplicate.** AF3 would rebuild a known fold and the docking result would be
predictable from the parent's structures.

Also cut: MASTL (100% to the solved GWL construct), MAST2/3/4 (~90% to each
other), WNK2/WNK4, ACVR1C (83.8% TGFBR1 — a weak choice despite being in the
round-1 submission), MAP3K6 (79.9% MAP3K5), MAPK4 (75.1% MAPK6), STK32C (69.3%
STK32A).

### Stage 4 — Pre-AF3 sanity check

**Not a filter — it eliminated nothing.** AlphaFold **DB** is EBI's database of
precomputed AlphaFold2 monomer models; nothing is predicted here, the models are
downloaded and pLDDT is read from the B-factor column. It is free and runs before
any AF3 quota is spent: if the apo AF2 model is already poor at the ATP site, the
AF3 co-fold probably will be too.

Reported per construct: mean pLDDT over the construct and the kinase domain,
pLDDT at the G-loop / β3 Lys / catalytic Asp / DFG / APE and at UniProt's ATP
binding sites, and the length of any low-confidence run (< 70) at either
terminus.

This is **not** the AF3 QC in `CLAUDE.md` (pocket pLDDT within 4.5 Å of ATP,
ligand ipTM, clashes) — that needs a co-folded ligand, which an apo model lacks.

4 of 26 cannot be checked: TRIO, KALRN and SPEG have kinase domains beyond the
end of their AFDB fragment, and OBSCN (7968 aa) has no AFDB model.

### Stage 5 — Biology triage

Everything up to here is sequence and structure. Stage 5 asks whether an
**ATP-competitive inhibitor of this kinase would be a sensible thing to make**.
The criteria are in `biology-filter.md`; `scripts/apply_biology_filter.py` is the
record of applying them, with the tier and rationale for all 26 genes, and writes
`results/af3_jobs_biology_filtered.csv`.

**This stage is a manual curation, not a computation.** The script holds a
hand-written table; rerunning it recomputes nothing. Evidence was checked against
the published literature; rows that could not be confirmed say so rather than
guessing.

Criteria, applied in order:

1. **Therapeutic directionality (hard gate).** An ATP-pocket inhibitor *reduces*
   activity, so the disease must be driven by too much of it. Drop tumour
   suppressors, negative regulators, loss-of-function Mendelian diseases, and
   anything whose rationale needs agonism.
2. **Catalytic / ATP-pocket dependency (hard gate).** Drop targets whose
   disease-relevant function is a scaffolding role, a different domain on the
   same protein, or requires a degrader or antibody instead.
3. **Strength of evidence.** In vivo perturbation > cellular dependency >
   expression correlation > GWAS proximity. A kinase sitting next to the real
   causal gene is not a target.
4. **Safety and essentiality.** Drop severe vital-organ LoF phenotypes
   (cardiomyopathy, myopathy, deafness, neurodevelopmental defects). Favour
   tissue-restricted expression.
5. **Selectivity and whitespace.** Re-reads `ident_to_solved`; flags crowded
   chemical space.
6. **Tdark rule.** A Tdark kinase with no credible functional evidence goes to
   tier 2 (*insufficient evidence*) — never tier 1 on invented biology, never
   tier 3 merely for being understudied.

| Tier | Genes | Jobs | Meaning |
|---|---|---|---|
| 1 — advance | **2** | 2 | clear inhibition rationale + functional evidence + safe pocket |
| 2 — conditional hold | **13** | 17 | plausible but blocked by one major caveat |
| 3 — drop | 11 | 11 | fails a hard gate |

**Tier 1:** TSSK6, CDK20.

**Tier 2:** PSKH1, TSSK4, NEK11, NEK3, TESK1, MOS, UHMK1, NIM1K, LMTK2, MOK,
and the three Tdark candidates PDIK1L, SBK2, NRK.

**Tier 3, with the gate each one fails:**

| Gene | Fails on |
|---|---|
| MATK | Negative regulator — a CSK-family kinase that inactivates Src-family kinases, so inhibiting it *de-represses* oncogenic signalling |
| AMHR2 | LoF disease (persistent Müllerian duct syndrome) and the rationale needs AMH **agonism**, not blockade |
| TRIO | The uveal-melanoma driver is the **RhoGEF domain**; the kinase domain has no disease role |
| KALRN | Same architecture as TRIO, unstudied kinase domain, GWAS-only associations |
| ANKK1 | Textbook **GWAS bystander** — the Taq1A polymorphism lies in ANKK1 but acts on neighbouring *DRD2* |
| STK36 | Homozygous LoF causes primary ciliary dyskinesia, and the GLI2 role is reported to be **non-catalytic** |
| MYO3A | LoF causes nonsyndromic deafness DFNB30; function is motor/scaffold in stereocilia |
| SPEG | LoF causes centronuclear myopathy with dilated cardiomyopathy — vital tissues |
| OBSCN | Cancer-associated events are **truncations** (loss, not gain); degenerate DIK motif; 7968 aa |
| MAP3K4 | Directionality genuinely ambiguous (the p38 arm is often tumour-suppressive); KO causes exencephaly |
| PKDCC | Only human phenotype is LoF skeletal dysplasia — a real loss, since it is the most structurally distinct candidate at 14.9% identity |

**What this stage costs.** It removes the targets the earlier stages liked most on
structural grounds. PKDCC was the single most structurally novel kinase in the
set and fails on biology. Conversely it keeps targets with unremarkable Pharos
Novelty — CDK20 at 0.012 is near the bottom of the Novelty ranking and has the
best in vivo evidence of any candidate. Another reason not to rank on Novelty.

**Where the two filters disagree.** TSSK6 and CDK20 are both Tbio with low
Novelty, so a Novelty-ranked shortlist would have missed both. All three Tdark
candidates survive only as tier 2 — understudied kinases cannot clear an
evidence bar by construction, which is the honest result, not a pipeline failure.

---

## Tiers


`results/af3_candidates.csv`, 67 protein kinases with no kinase-domain structure.

| Tier | n | Meaning |
|---|---|---|
| `A_submit` | **26** | passes everything |
| `B_redundant_with_solved_homologue` | 13 | ≥ 60% identical to a solved kinase |
| `C_degenerate_atp_site` | 5 | curated but no DFG-type Asp: WNK2, WNK4, STYK1, RPS6KL1, ADCK2 |
| `C_uncurated_no_motifs` | 23 | established pseudokinases: SCYL1/2/3, NRBP1/2, CAMKV, TRIB3, STRADB, ALPK2/3, PSKH2, … |

That tier C recovers the known pseudokinases independently is a check that the
motif rules are behaving.

---

## Current AF3 job list

**Approved queue:** `data/af3_inputs/alphafold_server_jobs_biology.json` — 5 jobs,
1606 residues. Built with `--queue biology --benchmark CDK2`. Each job is one
protein chain + `CCD_ATP` + 1 `MG`.

| Job | Role | Why |
|---|---|---|
| `TSSK6_1-273_ATP_Mg` | target | tier 1, contraception |
| `CDK20_1-346_ATP_Mg` | target | tier 1, HCC |
| `PDIK1L_1-341_ATP_Mg` | target | Tdark whitespace, most structurally distinct kept target (27.8%) |
| `SBK2_1-348_ATP_Mg` | target | Tdark whitespace, best apo model (93.5) |
| `CDK2_1-298_ATP_Mg` | **benchmark** | positive control, see below |

NRK is the third Tdark gene in tier 2 and is **excluded on purpose**: 59.5%
identity to MINK1 is barely inside the redundancy cut, it is the only
`borderline` row in the pLDDT check (G-loop 67), and at 1582 aa it is the only
one that would need a trim, which is unverified. All five jobs in the queue are
full-length single-domain constructs, so no trim is assumed anywhere.

### Why there is a benchmark job

Every candidate was selected for having **no** experimental structure, so the
queue by itself cannot say whether AF3 co-folding or Vina docking got the answer
right — there is nothing to compare against. CDK2 is solved **with ATP + Mg<sup>2+</sup>**
(PDB **1HCK**, 1.9 Å), so running it through the identical pipeline — co-fold,
strip the ligand, PrankWeb, Vina redock — measures both methods against
experiment. That is what makes the docking-vs-co-folding comparison meaningful.
It is also the closest solved relative of CDK20, the tier-1 oncology target.

CDK2 is **not** a drug target here and carries `role = benchmark` in
`results/af3_jobs_biology.csv`. Benchmarks are defined in `BENCHMARKS` in
`scripts/make_af3_inputs.py` and read their kinase domain straight from UniProt,
since they are not in the candidate CSV.

This is allowed by criterion 5 of `biology-filter.md`, which permits tagging a
target as a *Positive Control / Benchmark* for the AF3 + docking pipeline.

### What the benchmark returned

`scripts/validate_cdk2_1hck.py` superposes the co-folded CDK2 model on 1HCK and
measures the ATP RMSD. 1HCK and the construct share UniProt numbering exactly
(both P24941 1-298; 1HCK is missing only the disordered 37-40), so 294 residues
map one to one.

| frame | CA RMSD | ATP | adenine | ribose | triphosphate | Mg<sup>2+</sup> |
|---|---|---|---|---|---|---|
| global, 294 CA | 0.51 | 0.40 | 0.24 | 0.47 | 0.43 | 0.37 |
| pocket, 22 CA | 0.33 | **0.39** | 0.23 | 0.48 | 0.42 | 0.36 |

All distances in Å, `model_0`, with the chemically equivalent terminal phosphate
oxygens permuted to their best match. Matched atom name to atom name instead,
the same pose reads 1.24 Å, because AF3 labels all six terminal oxygens the other
way round; the three P atoms agree to 0.29–0.41 Å, so it is a labelling
difference and not a displacement. Both numbers are in the CSV.

The ligand number to quote is the pocket frame:
**ATP RMSD 0.39 Å**, five times inside the 2 Å convention for a correct pose,
and the two frames agree to 0.01 Å, so the fold is not being used to hide a
misplaced ligand. Across the five seeds the pocket-frame ATP RMSD is 0.39, 0.40,
0.47, 0.40, 0.40 Å — not a lucky seed. The contacts reproduce the crystal to
within 0.1 Å (ATP N1–Leu83 N 3.27 vs 3.28; N6–Glu81 O 2.84 vs 2.79;
Lys33 NZ–phosphate 2.86 vs 2.91; Asp145–Mg<sup>2+</sup> 2.19 vs 2.10).

**This is a recall test, not a blind prediction.** 1HCK was deposited in 1996,
well before AF3's training cutoff, and AlphaFold Server ran with structure
templates enabled — four CDK2 holo entries were pulled (6Q4G, 1OIT, 6GUE, 2IW8;
not 1HCK, and templates give protein structure only, not the ligand). 0.39 Å is
therefore an upper bound on what to expect for the unsolved targets. It is still
the right benchmark, because the four real targets were templated identically
from homologous kinases, four hits each. What it licenses is the pipeline, not
the four poses individually.

### Superseded queues

`alphafold_server_jobs_tierA.json` — 30 jobs, 26 proteins, 9932 residues; the
structurally filtered set, **before** the biology triage. Useful as the audit
trail of what stage 5 removed.

Job naming: `SYMBOL_<start>-<end>_ATP_Mg`.

**Construct rules**

- Trim to the kinase domain ± **25** residues when the chain carries > 120
  residues beyond the domain. Multidomain proteins and receptors must be trimmed
  — extracellular and transmembrane regions are irrelevant to the ATP site and
  hurt the model.
- Also submit the **full-length** twin when the whole chain is ≤ 450 aa, so AF3
  QC can show that trimming did not change the fold. This applies to PSKH1,
  UHMK1, NIM1K and MOK, which is why 26 proteins give 30 jobs.
- Manual overrides go in `CONSTRUCT_OVERRIDE`, citing the pLDDT check. NRK is
  trimmed to 17-338 because its padded construct began with 16 residues below
  pLDDT 70.

**Validation before upload:** JSON parses, job names unique, every job has
protein + ATP + Mg, no non-standard residues, and each trimmed sequence is
exactly that slice of the full-length one.

### Tdark candidates

| Symbol | UniProt | Novelty | aa | ATP-site pLDDT | Closest solved |
|---|---|---|---|---|---|
| PDIK1L | Q8N165 | 0.46 | 341 | 87.7 | 27.8% STK33 |
| SBK2 | P0C263 | 0.27 | 348 | 93.5 | 31.6% TNK1 |
| NRK | Q7Z2Y5 | 0.18 | 1582 | 84.0 | 59.5% MINK1 |

All three Tdark candidates in tier A. NRK is borderline on redundancy (59.5%)
and its G-loop pLDDT is 67 — though an apo model is expected to get the G-loop
wrong, since it is disordered until a nucleotide binds.

### Most structurally distinct candidates

PKDCC (14.9%), MOS (30.9%), UHMK1 (31.6%), SBK2 (31.6%), PDIK1L (27.8%).

> **Caveat on ranking.** Pharos Novelty measures absence of literature, which is
> exactly what made the retrogenes rank first. It is not a measure of target
> quality. Pick the final target on biology plus `ident_to_solved`, not on
> Novelty.

---

## Scripts and outputs

Each script writes a CSV to `results/` and prints the table.

| Script | Output |
|---|---|
| `scripts/check_kinase_domain_pdb.py` | `results/pdb_kinase_domain_check.csv` |
| `scripts/select_af3_targets.py` | `results/af3_candidates.csv` |
| `scripts/afdb_plddt_check.py` | `results/afdb_plddt_check.csv` |
| `scripts/apply_biology_filter.py` | `results/af3_jobs_biology_filtered.csv` |
| `scripts/make_af3_inputs.py` | `data/af3_inputs/*.json`, `results/af3_jobs*.csv` |
| `scripts/af3_qc.py` | `results/af3_qc.csv` |
| `scripts/validate_cdk2_1hck.py` | `results/cdk2_1hck_validation.csv`, `data/structures/cdk2_model_0_on_1hck.cif` |
| `scripts/prepare_receptors.py` | `results/receptor_prep.csv`, `data/prepared/*_apo.pdb`, `*_ATP_ref.sdf` |
| `scripts/pocket_detection.py` | `results/pocket_detection.csv` |
| `scripts/prepare_docking.py` | `results/docking_prep.csv`, `data/prepared/*.pdbqt`, `*.box.txt` |
| `scripts/atp_redock_control.py` | `results/atp_redock_control.csv` |
| `scripts/docking_vs_cofolding.py` | `results/docking_vs_cofolding.csv` |
| `scripts/crystal_receptor_control.py` | `results/crystal_receptor_control.csv`, `results/pocket_sidechain_deviation.csv`, `data/prepared/CDK2xtal*` |
| `scripts/ligand_rmsd.py` | *(shared helper, no CSV)* — imported by both docking scripts so they cannot drift apart |
| `scripts/prepare_ligand_library.py` | `results/ligand_library_prep.csv`, `data/enamine/screen_3d/shard_*.sdf` |
| `scripts/filter_library.py` | `results/library_filter.csv`, `data/enamine/screen_sets/*.csv` |
| `scripts/seed_consistency.py` | `results/seed_consistency.csv` |
| `scripts/prepare_screen_pdbqt.py` | `results/screen_pdbqt_prep.csv`, `data/enamine/screen_pdbqt/` |
| `scripts/prodigy_lig_validation.py` | `results/prodigy_lig_validation.csv`, `data/prepared/prodigy/*.pdb` |
| `scripts/make_figures.py` | `results/figures/*.png`, `results/figures/pml/*.pml` |
| `scripts/run_screen.py` | `results/screen_<TARGET>.csv`, `results/screen_<TARGET>_poses/` |
| `scripts/pack_screen_inputs.py` | `screen_inputs_<TARGET>.tar.gz` (gitignored) |
| `scripts/run_boltz.sh` | *(the exact Boltz-2 invocation, run on a second machine)* |
| `scripts/boltz_vina_comparison.py` | `results/boltz_vina_comparison.csv` |
| `scripts/export_poster_structures.py` | `results/figures/poster_figures/structures/` — inputs for the ChimeraX panels |

Superseded, kept for the audit trail: `results/pdb_check.csv`,
`pdb_check_filtered.csv`, `pdb_check_shortened.csv`, `catalytic_check.csv`
(the stage-1/2 outputs from the notebook, before the protein-kinase and
domain-coverage fixes), and `data/af3_inputs/alphafold_server_jobs.json`
(round 1) plus `alphafold_server_jobs_round2.json` (a 7-job subset of tier A).

### Reproduce

```bash
uv sync
uv run python scripts/check_kinase_domain_pdb.py
uv run python scripts/select_af3_targets.py
uv run python scripts/make_af3_inputs.py --all
uv run python scripts/afdb_plddt_check.py
uv run python scripts/apply_biology_filter.py
uv run python scripts/make_af3_inputs.py --queue biology --benchmark CDK2
uv run python scripts/af3_qc.py
uv run python scripts/validate_cdk2_1hck.py
uv run python scripts/prepare_receptors.py
uv run python scripts/pocket_detection.py
uv run python scripts/prepare_ligand_library.py   # ~24k conformers, slow
uv run python scripts/filter_library.py
```

Pocket detection needs P2Rank and fpocket run first; neither is a Python
dependency, and both live in the gitignored `tools/`.

P2Rank is pinned at **2.5.1** (its README documents 2.6, but only an alpha
exists) and needs Java 17+:

```bash
tools/p2rank-2.5.1/p2rank_2.5.1/prank predict \
    -f data/prepared/<SYMBOL>_apo.pdb -c alphafold -o results/p2rank/<SYMBOL>
```

fpocket **4.2.2** is not packaged for Ubuntu 24.04, so it is built from source
(`libnetcdf` and `libstdc++` needed; no `make install`, so no root). It writes
its output beside its input, hence the copy:

```bash
cd tools/fpocket-src && make -j4
cp data/prepared/<SYMBOL>_apo.pdb results/fpocket/
tools/fpocket-src/bin/fpocket -f results/fpocket/<SYMBOL>_apo.pdb
```

The last two need the AF3 outputs extracted from `data/af3_outputs/` into
`data/af3_models/`. The validation also needs the crystal, which is cached at
`data/structures/pdb/1hck.cif`; refetch it with

```bash
curl -o data/structures/pdb/1hck.cif https://files.rcsb.org/download/1HCK.cif
```

UniProt JSON and AlphaFold DB models are cached under `data/raw/uniprot_json/`
and `data/structures/afdb/` (both gitignored, both refetched on demand), so
reruns are offline and fast. The first run of `select_af3_targets.py` takes a
few minutes: it aligns every candidate against 355 reference kinases.

---

## Receptor preparation

`scripts/prepare_receptors.py` → `results/receptor_prep.csv`. Strips ATP and
Mg<sup>2+</sup>, trims low-confidence termini, and writes the co-folded ATP back
out as a reference ligand (`data/prepared/<SYMBOL>_apo.pdb`, `_ATP_ref.sdf`).

One trim rule, AlphaFold's own threshold: walk in from each terminus while the
residue's mean pLDDT is < 70 and stop at the first confident residue. No
per-target tuning. Internal low-confidence loops are left alone — cutting them
would break the chain, and they are not what distorts a docking box.

| Symbol | model | apo | N-term trim | C-term trim | pocket pLDDT |
|---|---|---|---|---|---|
| TSSK6 | 273 | 266 (2–267) | 1 | 268–273 | 86.0 → 86.0 |
| CDK20 | 346 | 304 (1–304) | — | 305–346 | **79.8 → 85.3** |
| PDIK1L | 341 | 330 (6–335) | 1–5 | 336–341 | 87.1 → 87.1 |
| SBK2 | 348 | 309 (23–331) | 1–22 | 332–348 | 89.8 → 89.8 |
| CDK2 | 298 | 298 (1–298) | — | — | 94.1 → 94.1 |

**This resolved CDK20's borderline QC verdict.** Its disordered C-terminal tail
reaches *into* the ATP site — Arg305 at 2.8 Å and His319 at 2.72 Å with pLDDT 37
— so those atoms were being counted in the pocket mean and dragging it under the
bar. The catalytic geometry was never the problem. Trimming a residue that
contacts the ligand is correct here but has to be stated, so the script prints
every such residue.

CDK2 needed no trim, and its only sub-70 stretch is 36–42 — the same loop 1HCK
could not resolve. Prediction and crystal are disordered in the same place.

## Pocket detection

The co-folded ATP already defines the docking box, so pocket detection is **not**
needed to dock. Its value is as an unbiased check: does a method that never saw
the ligand rank the ATP site first? The receptors handed to both tools contain
zero `HETATM` records.

`scripts/pocket_detection.py` → `results/pocket_detection.csv`.

| Symbol | P2Rank rank | recall | fpocket rank (druggability) | recall |
|---|---|---|---|---|
| TSSK6 | **1** | 0.87 | **1** | 1.00 |
| CDK20 | **1** | 0.85 | **1** | 0.85 |
| PDIK1L | **1** | 0.75 | 3 | 0.90 |
| SBK2 | **1** | 0.84 | 4 | 0.92 |
| CDK2 | **1** | **1.00** | **1** | 0.96 |

P2Rank 2.5.1 (config `alphafold`) ranks the ATP site first in all five; the
benchmark recovers the contact set perfectly, which validates the scoring as well
as the prediction. fpocket 4.2.2 **locates** the site in all five (recall
0.85–1.00, centre 0.6–3.0 Å) but **ranks** it first in only three.

Two things worth stating in the methods:

- fpocket's pocket *numbering* is its default `Score` order, which is not a
  druggability ranking and buries the ATP site at 19th–22nd. Ranked by
  Druggability Score, which fpocket's own documentation recommends for drug
  targets, it is first in three. Report which ranking is used.
- The pockets that outrank ATP in PDIK1L and SBK2 are **not** disordered-region
  artifacts — mean pLDDT 89.5 and 95.2. They are real C-lobe cavities. A
  small-cavity bias in the druggability score is the obvious suspect (13–16
  residues against the ATP pockets' 30–35), but that is untested and is recorded
  as a hypothesis, not a conclusion.

**PDIK1L is independently the weakest target on both methods** — lowest P2Rank
recall, thinnest margin, and an fpocket druggability of 0.043 against a rival's
0.633. There is a structural reason the QC metric could not see: four residues at
pLDDT 44–54 sit 6.0–7.5 Å from the ATP, just *outside* the 4.5 Å pocket cut, so
its pocket pLDDT of 87.1 reads clean while the rim does not. CDK2 has no sub-70
residue within 8 Å. Dock PDIK1L with more caution.

DoGSiteScorer was **dropped by decision**, not merely skipped. It has no CLI,
so it would mean manually uploading unpublished predicted structures to a third
party, and fpocket's Druggability Score already supplies the 0-1 druggability
number that was the only reason to want it.

## Docking: the control and the method comparison

Two separate things, deliberately split into two scripts sharing one RMSD module
so they must measure identically.

**Only CDK2 is a control.** It has a crystal, so both methods can be scored
against experiment. The other four were selected for having no structure, so for
them a redock reports method *agreement*, not accuracy — a low RMSD could equally
be two methods failing the same way. They are not a validation; they are Report
#2's deliverable.

### The control — `scripts/atp_redock_control.py`

1HCK is superposed onto the apo model on the 22 pocket CA atoms (0.33 Å) and the
**crystal** ATP is carried into the model frame. The crystal moves; the docked
pose is never touched, because moving it is what would hide a placement error.

| comparison | whole | adenine |
|---|---|---|
| AF3 co-fold vs crystal | **0.39** | 0.23 |
| Vina **top-scored** vs crystal | 2.42 | **2.84 — fails the 2 Å bar** |
| Vina best-by-adenine (pose 4 of 9) | 1.97 | **0.34** |
| Vina best-by-whole (pose 7 of 9) | **0.42** | 0.39 |

Two of the nine poses have essentially correct adenine, at ranks 4 and 7, while
the top-ranked pose sits 2.84 Å out — and the whole ensemble spans 0.34
kcal/mol, inside Vina's own error, so the ranking is effectively noise.

**This section used to conclude "Vina's search succeeded and its scoring
function failed". Every number above stands; the attribution does not.** This
redock is into the AF3 apo model, so it never tested the receptor — see the
next section.

Either way: **judge a redock on whether the reference pose appears in the
ensemble, not on whether Vina ranked it first.**

### The receptor, not the scoring function — `scripts/crystal_receptor_control.py`

The one variable the control above never changed. The same ligand, the same box
file (asserted identical by the script, not assumed), `--cpu 1`, two receptors:
the AF3 model, and one built from 1HCK superposed onto it.

| Receptor | Exhaustiveness | Top-ranked pose, adenine | Closest pose | Its rank |
|---|---|---|---|---|
| AlphaFold3 model | 32 | 2.92 Å — fails | 0.34 Å | 4 of 9 |
| **1HCK crystal** | 32 | **0.38 Å — passes** | 0.33 Å | 4 of 9 |
| AlphaFold3 model | 8 | 2.83 Å — fails | 0.37 Å | 2 of 3 |
| **1HCK crystal** | 8 | **0.45 Å — passes** | 0.45 Å | 1 of 3 |

**Swap the receptor and the ranking comes right, at both search strengths.** The
last two columns barely move — the search was never the problem. What changes is
the pose a screen would actually take.

**The mechanism is the side chains**
(`results/pocket_sidechain_deviation.csv`). Over the same 22 pocket residues the
backbone agrees to 0.36 Å and the co-folded ATP to 0.39 Å, but the side chains
sit **0.97 Å** apart — Thr14 1.99, Phe82 1.82, Glu81 1.52, Gln131 1.42, Glu12
1.36. Phe82 and Glu81 are the hinge. **No QC metric in this project reports that
number:** pocket pLDDT, ATP RMSD and CA RMSD are all blind to it.

Two caveats belong with this, not under it. Redocking ATP into its own cognate
crystal is **self-docking**, the most forgiving test there is, so part of the
crystal arm's success is the easiness of the test; and this is **one protein
with one ligand**, so the direction is unambiguous but the magnitude is not
generalisable.

A rival explanation — that the screen's bigger box and exhaustiveness 8 had
simply under-powered the search — was tested and **is false**. At screen
settings CDK2 still finds the crystal pose (0.37 Å, rank 2 of 3) and TSSK6
recovers its own co-folded ATP at 0.97 Å ranked first.

### Docking vs co-folding — `scripts/docking_vs_cofolding.py`

| Symbol | top adenine | ranked 1st? | best adenine | its rank |
|---|---|---|---|---|
| TSSK6 | 0.99 | yes | 0.78 | 5/9 |
| CDK20 | 2.91 | no | 1.12 | **9/9** |
| PDIK1L | 1.02 | yes | 1.02 | 1/9 |
| SBK2 | 0.46 | yes | 0.46 | 1/9 |

The co-folded pose is **present in Vina's ensemble for all five targets**
(adenine 0.34–1.12 Å) but ranked first for only three. CDK20's agreeing pose is
ranked dead last of nine — not a method disagreement, but the same ranking
failure the control exposes. Without the control, CDK20 would have been written
up as docking and co-folding disagreeing.

Whole-molecule RMSD is dominated by the triphosphate throughout (3.20–6.77 Å
against adenine's 0.46–2.91): the receptor PDBQT has no Mg<sup>2+</sup>, so there
is nothing to chelate. Judge adenine first.

**Headline: comparable sampling accuracy, very different ability to identify the
right answer.** Co-folding gets there in one shot; docking gets there too but
cannot say which of its nine answers it is. This is also why the screen must not
be ranked on Vina score alone, and why the focused re-dock of hits matters.

### Reproducibility caveat

`vina --seed 42` is reproducible only for a fixed binary version **and** a fixed
thread count, because Vina splits its search across CPUs. All five targets must
be docked in one environment, or the control cannot license reading the four.
~14 min per target at exhaustiveness 32 (Vina 1.2.5, 9 poses).

## Seed consistency of the co-folded pose

`scripts/seed_consistency.py` → `results/seed_consistency.csv`.

Model QC judged only `model_0`, and `model_0` then quietly took on two
load-bearing jobs: it is the reference the docking comparison is measured
against, **and** via `--box_enveloping` it defines every docking box. Both rested
on a single seed until this was checked.

Each seed is superposed onto `model_0` over the pocket Cα atoms — the same 4.5 Å
cut used in QC, receptor prep and the docking scripts — and its ATP carried into
`model_0`'s frame. RMSD then uses the same `ligand_rmsd.rmsd_in_place` as
everything else, so the numbers are directly comparable.

Worst RMSD against `model_0` across seeds 1–4:

| Symbol | adenine max | adenine mean | triphosphate max | pocket CA max |
|---|---|---|---|---|
| TSSK6 | 0.53 | 0.23 | **3.32** | 0.95 |
| CDK20 | 0.26 | 0.17 | 2.69 | 0.53 |
| PDIK1L | 0.48 | 0.38 | 2.05 | 0.20 |
| SBK2 | 0.15 | 0.10 | 0.72 | 0.26 |
| CDK2 (benchmark) | 0.19 | 0.08 | 0.14 | 0.19 |

**The adenine pose is reproducible everywhere (≤ 0.53 Å), so `model_0` is not a
lucky draw** — the comparison reference and the boxes are both safe to stand on.

**The triphosphate is not**, reaching 3.32 Å on TSSK6. This is an *independent*
reason to judge adenine first, on top of the missing-Mg<sup>2+</sup> argument
that applies to docking: Mg<sup>2+</sup> **is** present in the AF3 models here
and the triphosphate still wanders, so it is intrinsically the uncertain part
rather than an artifact of receptor preparation.

Like the docking comparison, this measures **agreement, not accuracy** — all five
seeds could in principle be wrong the same way. Only the CDK2 row has a crystal
behind it, and it is the tightest of the five.

## Ligand library

`Enamine_Kinase_Hinge_Binders_Library_plated_24000cmpds_20261025` — 24,000
compounds, CSV + SMILES + SDF. **Not in git and never pushed**: the SDF alone is
59.8 MB, past GitHub's 50 MB warning, and both `data/raw/` and `data/enamine/`
are gitignored. The version and date are recorded here instead.

It validates clean — 24,000 records in all three formats, unique catalog IDs,
SMILES byte-identical between CSV and SMILES file, zero RDKit parse failures, no
charged species, 23,578 Lipinski-clean.

### Preparation

Three things stop the delivered files being docked, all handled by
`scripts/prepare_ligand_library.py`:

| Issue | Handling |
|---|---|
| **SDF is 2D** (`RDKit 2D`, all Z = 0.0000) | ETKDGv3 embed + MMFF94 minimisation |
| **138 multi-component SMILES** (salts) | largest fragment kept |
| **8,730 (36%) unassigned stereocentres** | one isomer each, chosen deterministically |

Reproducible: fixed seeds throughout, verified by two runs producing a
byte-identical SDF. Each record carries `input_smiles` and `chosen_smiles`, so
any pose traces back to the exact molecule docked.

**Caveat that belongs in the report:** for those 8,730 compounds the docked
configuration is an arbitrary choice, so a hit among them may have been scored
in the wrong configuration. Re-run with `--stereo all` for the focused hit
re-dock before reading any rank as a statement about an enantiomer.

### Filtering

Preparation builds **23,956 of 24,000 (99.8%)** — 12 shards, 91.6 MB. The 44
failures are all embedding failures and are not size-related.

Two stages: a shared lead-like filter (HBD 1–3, cLogP 1.0–4.5, logS > −5.0,
TPSA 50–120, RotBonds ≤ 8, desalted MW 250–500) keeping **10,705 of 24,000
(44.6%)**, then a per-target size cap from the fpocket pocket volume, then a
check that a 3D structure actually exists — 11 of the 44 failures fall inside
`pass_core`, so without it the screen sets would name ligands that silently
vanish at docking time. **`filter_library.py` therefore has to run after
`prepare_ligand_library.py`.** Final sets: 10,694 ligands for TSSK6 and PDIK1L,
10,692 for SBK2, 10,541 for CDK2 and CDK20.

An earlier AKT1 screen of this same library used tighter criteria (MW 300–450,
cLogP 1.5–3.8, logS > −4.5, HBA 3–7, TPSA 50–100, RotBonds ≤ 6), which keep only
3,858 here. They are not reused, because **the target-specific criteria earn
almost nothing on this library**: HBD and HBA remove 441 and 70 compounds at the
margin, since Enamine has already pre-selected for hinge binding. The cut is
really made by cLogP and logS, which are generic lead-likeness and solubility.

**The per-target cap turns out to be near-vacuous, and the report should say so.**
Pocket volumes span 2.7× (CDK20 753 Å³ to TSSK6 2069 Å³), but the naive cap for
CDK20 works out at 21 heavy atoms — below the library median of 24, and
contradicted by our own structures, since ATP (31 heavy atoms) is co-folded into
that pocket and passes QC. Floored at ATP's 31, the five sets come out 10,551 to
10,694, a 1.4% spread. The library is already too narrowly lead-like for a size
cut to bite. The mechanism is kept because it is correct, not because it shaped
the screen.

`results/library_filter.csv` is the auditable funnel — one row per compound,
pass/select flags as 0/1. It is trimmed to those flags plus Catalog ID and heavy
atoms (897 KB, against 6.6 MB with SMILES and the vendor's REAL-analog URLs,
which rejoin from the library CSV on Catalog ID). The per-target sets under
`data/enamine/screen_sets/` hold the full properties and are gitignored, but
reconstruct from this file.

CDK2 gets a screen set too, as the **screen's positive control** — the same
argument that justifies the co-folding benchmark. It is the one target whose
hits can be checked against known chemistry.

### PDBQT conversion

`scripts/prepare_screen_pdbqt.py` → `results/screen_pdbqt_prep.csv`, writing
`data/enamine/screen_pdbqt/<SYMBOL>/` (gitignored, 43 MB).

The shards are SDF and Vina reads only PDBQT. **All 10,694 compounds converted,
zero failures**, through Meeko's Python API rather than the CLI so that a
failure is attributable to a specific compound.

Two things worth recording:

- **One conversion serves all five targets.** The per-target sets differ only by
  a heavy-atom cap, so they are nested, and TSSK6's (cap 57) is a strict
  superset of the other four. The script verifies that before converting rather
  than assuming it.
- **`has_pdbqt` exists for the same reason as `has_3d`.** This is the third
  stage at which "you can only dock what was actually built" applies. Kept as
  its own column, so the funnel reports chemistry, 3D availability and PDBQT
  conversion as three separate things rather than collapsing them.

A mismatch to know about: Meeko's `TORSDOF` is **not** the filter's `RotBonds`.
The filter caps RDKit's `NumRotatableBonds` at 8, but Meeko counts the torsions
Vina will actually sample and reaches 10 for 103 of 10,694 compounds (1.0%). The
medians agree at 5, so compute estimates are unaffected — but the search space is
not capped at 8.

## Affinity: PRODIGY-LIG

`scripts/prodigy_lig_validation.py` → `results/prodigy_lig_validation.csv`.
PRODIGY-**LIG** 1.1.4 (not plain PRODIGY, which is for protein–protein
complexes), invoked as `prodigy_lig -c A B:ATP -i <complex.pdb>`.

Run before any hits exist, on the one system here whose structure is known, to
answer the question that decides whether it can rank anything: **if the pose
moves, how far does the predicted affinity move with it?** Five CDK2–ATP
complexes differing only in the ATP pose:

| complex | pose error vs crystal | predicted ΔG | Kd |
|---|---|---|---|
| crystal (1HCK) | 0 | −6.28 | 25 µM |
| co-fold | 0.39 Å | −6.08 | 35 µM |
| Vina closest (rank 7/9) | 0.42 Å | −6.17 | 30 µM |
| Vina best-adenine (rank 4/9) | 1.97 Å | −6.16 | 30 µM |
| Vina top-scored (rank 1/9) | 2.42 Å | −6.17 | 30 µM |

**It is pose-insensitive: 0.20 kcal/mol across every pose, and the top-scored
and closest poses differ by 0.00 despite sitting 2.4 Å apart.** PRODIGY-LIG
*characterises* a complex; it cannot rank poses and **does not rescue Vina's
ranking failure**. Judge geometry first, then affinity. That is consistent with
what it is — a contacts-based predictor intended for a complex already believed
correct.

Three caveats that belong in the methods rather than a footnote:

- **There is no matched experimental value**, and the script does not pretend
  otherwise. 1HCK is monomeric, cyclin-free, unphosphorylated CDK2, whereas the
  published ATP affinities are for the CDK2–cyclin A complex measured with a
  mant-ATP probe. Different protein state, different ligand. What is reported is
  pose agreement, not accuracy.
- The **contacts-only** model is used; the electrostatics variant needs a HADDOCK
  energy this project has no equivalent for. ATP is 4-minus, so this is the same
  blind spot that makes Vina's score meaningless for it — a cofactor is close to
  the worst case for both methods.
- Mg<sup>2+</sup> and waters are stripped from **all** complexes, the crystal
  included, so the comparison is about the pose and not about which structure
  happened to keep its ion.

25–35 µM is the right order for ATP on a cyclin-free monomeric kinase, and
weaker than the cyclin-bound figures as it should be. That is a plausibility
check on the magnitude, not a validation.

## Running the virtual screen

`scripts/run_screen.py` screens one target's prepared ligand set. It is built to
run unattended on a second machine while that machine stays usable: workers are
`nice`d, two cores are left free by default, and the run is resumable.

On a second machine the sequence is **clone, unpack, sync, install Vina, run**.
The unpack is easy to miss: a clone brings the scripts but none of the data.

```bash
git clone <repo> && cd sbdd-final
tar xzf screen_inputs_TSSK6.tar.gz      # REQUIRED - the inputs are gitignored
uv sync
uv run python scripts/run_screen.py --target TSSK6 --dry-run           # verify inputs
uv run python scripts/run_screen.py --target TSSK6 --limit 1 --jobs 1  # time it
nohup uv run python scripts/run_screen.py --target TSSK6 --reserve 4 --nice 15 \
    > results/screen_TSSK6.log 2>&1 &                                  # the real run
```

Vina must be on PATH — use the static binary from the AutoDock Vina GitHub
releases or conda-forge; the PyPI `vina` package needs compilation and usually
fails.

**Windows is supported.** `--nice` has no `os.nice` to use there, so it maps
onto a Windows priority class (BELOW_NORMAL, or IDLE at `--nice 15`+); core
counting falls back to `os.cpu_count()`. Background it with
`Start-Process -NoNewWindow` rather than `nohup`. Vina ships a Windows binary.
The startup banner names the priority mechanism in use.

**`--nice` runs opposite to the intuition.** Higher nice means *lower* priority
(−20 highest, +19 lowest), so a **high** `--nice` is what keeps the machine
usable: docking yields to everything else. The default is 10. Negative values
raise priority but need root. `--reserve` is the intuitive direction — higher
leaves more cores free.

To size a run on an unfamiliar machine, `--limit 1 --jobs 1` gives clean
single-core time with no worker contention, then
`hours = seconds × 10694 ÷ 3600 ÷ workers`. One ligand is a noisy sample — the
four timed here spanned 61–88 s — so `--limit 8 --jobs 1` gives something
steadier. Neither is wasted: those results are written and the full run skips
them.

**No GPU is involved, and MPS does not apply.** AutoDock Vina is CPU-only —
`vina --help` has no device flag, and MPS is Apple's machine-learning backend.
The GPU forks are third-party: Vina-GPU is OpenCL and its repository says macOS
is untested, Uni-Dock is CUDA-only, and VinaMetal is unaffiliated. None is
needed: the screen costs about 222 core-hours for TSSK6.

What the script does detect is **how to count cores**, which genuinely differs.
On Apple Silicon it sizes the pool from performance cores only
(`hw.perflevel0.logicalcpu`), because the efficiency cores are much slower and
would pace the whole run; on Linux it uses the process's CPU affinity mask, so
`taskset` and cgroup limits are respected. `--jobs` overrides both.

Every ligand is docked with `--cpu 1`, which makes the screen **reproducible on
any machine with the same Vina version** — Vina's seed only reproduces for a
fixed binary *and* thread count, so the earlier four-core runs in this project
are reproducible only on the machine that produced them. A `.meta` file pins the
version and the script refuses to append results from a different one.

### Moving the inputs

The receptor, box and 10,694 ligand PDBQTs are gitignored, so a clone elsewhere
has the scripts but no data:

```bash
uv run python scripts/pack_screen_inputs.py --target TSSK6
```

produces a 5.4 MB `screen_inputs_TSSK6.tar.gz` to unpack at the repo root on the
other machine. It excludes the Enamine library and the 3D shards — those are the
account-gated vendor files and are not needed to dock.

### Cost

A 4-ligand smoke test gave **61–88 s per ligand per core (mean 75 s)**, so
TSSK6's 10,694 ligands are **~222 core-hours**: roughly 2.3 days on 4 cores,
~28 h on an 8-P-core M1, ~22 h on a 10-core M1 Max. An earlier estimate here of
5,000–10,000 core-hours for all five targets was about 7× too pessimistic — it
scaled from the ATP redock and under-credited how much cheaper a 5-torsion
lead-like ligand is than 15-torsion ATP. With n=4 and a wide range, treat these
as an order of magnitude rather than a schedule.

**Measured against the real run: 114.9 core-hours**, about half the 222
predicted. The estimate was in the right order but the direction of its error is
worth keeping — a four-ligand sample spanning 61–88 s cannot do better than that,
and the earlier 5,000–10,000 core-hour figure it replaced was 7× too pessimistic
in the other direction. Both errors came from extrapolating across a large
change in ligand flexibility, which is the lesson.

### Results

`results/screen_TSSK6_results/` (the CSV is tracked; the raw poses are not).

| | |
|---|---|
| Ligands docked | **10,694**, status `ok` for every one |
| Parameters | exhaustiveness 8, 3 modes, seed 42, `--cpu 1`, padding-8 box |
| Cost | 114.9 core-hours |
| Score range | −11.010 to −5.010, median −7.999 |
| Top 1% cutoff | −9.852 (107 compounds) |

Read the ranking with the caveat the CDK2 control established: the top of the
list is a **shortlist for a focused re-dock**, not an ordering to believe. The
control measured a nine-pose ensemble spanning 0.34 kcal/mol — inside Vina's own
error — with the correct pose ranked 7th.

## Boltz-2 re-scoring of the shortlist

`scripts/boltz_vina_comparison.py` → `results/boltz_vina_comparison.csv`,
figures `fig10`–`fig12`. The top 1% of the TSSK6 screen (**107 compounds**) were
co-folded with Boltz-2 (`--use_potentials`, 5 affinity samples, seed 42; exact
invocation in `scripts/run_boltz.sh`) and compared to their Vina poses.

**This is a method comparison, not a validation.** TSSK6 has no crystal, so
neither method has ground truth — the same framing as `docking_vs_cofolding.py`.
Three findings that come apart in the data:

| Question | Measure | Answer |
|---|---|---|
| Same pocket? | Jaccard at 4 Å | **yes** — median 0.38, 9 of 16 residues |
| Same pose? | RMSD, Vina best of 3 | **no** — 1 of 107 within 2 Å, median 5.9 Å |
| Same ranking? | Spearman on pIC<sub>50</sub> | **no** — ρ = −0.11, p = 0.26 |
| A binder at all? | Boltz binary probability | **no** — max 0.34, median 0.11, bar 0.5 |
| Pose confident? | ligand ipTM | **yes** — median 0.92 |

- **Boltz-2 is confident about the pose and unconvinced about the binding.**
  Report both; either alone misleads.
- **The ranking null is range-restricted.** The 107 span 1.16 kcal/mol of Vina
  score, inside Vina's own error. It shows Vina's ordering *within the
  shortlist* carries nothing Boltz recognises, not that the methods disagree in
  general.
- **The hinge is weakly engaged.** Only 50 of 107 Boltz poses make the Ala93 N–H
  contact, 5 make Glu91 C=O, and **3 make both**. For a library Enamine
  pre-selected as hinge binders, that is a poor result and belongs on the poster.
- **`--use_potentials` does not resolve undefined stereochemistry — it enforces
  what it was given.** 35 of the 107 carry the arbitrary configuration RDKit
  chose at prep time, fully specified as `[C@@H]`/`[C@H]` in the input SMILES,
  so the chirality potential held that choice in place. Verified by reading the
  configuration back off all 107 predicted structures: it reproduces the input
  SMILES every time.

### The one compound where both methods agree

**Z1872877364** (`ligand_106`),
`COc1ccccc1-c1noc(C2CCN(Cc3ccc4cn[nH]c4c3)CC2)n1`, 29 heavy atoms:

| Measure | Value | Rank of 107 |
|---|---|---|
| Ligand RMSD, Vina vs Boltz-2 | **1.94 Å** | **1** |
| Pocket overlap (Jaccard) | **0.714** — 15 of 17 | **1** |
| Centroid distance | 1.02 Å | — |
| Boltz ligand ipTM | 0.944 | 21 |
| Boltz pIC<sub>50</sub> | 5.31 (≈ 4.9 µM) | 51 |
| Boltz binder probability | 0.110 | 58 |
| Vina score | −9.856 | 106 |
| Hinge Ala93 N–H / Glu91 C=O | 3.01 Å ✓ / 3.83 Å ✗ | — |
| Unassigned stereocentres | **0** — nameable without a re-dock | — |

**It is the best-supported pose, not a hit**, and Vina ranks it 106th of 10,694.
That is the CDK2 control's lesson reappearing in real screening data without a
crystal to see it with. Labelled in `fig12` and rendered in `panel3`.

## What is left

Nothing blocks the poster. What a continuation would do:

1. **Re-dock the shortlist at exhaustiveness 32–64** before trusting any ranking.
2. **Re-dock the 35 ambiguous compounds with `--stereo all`.** Until then a hit
   among them says nothing about a specific enantiomer. Z1872877364 is not one
   of them.
3. **Check the CDK2 hits against ChEMBL** — CDK2 is in the screen as the
   positive control precisely so this is possible.
4. **Screen the other four targets.** Only TSSK6 has been screened; the
   receptors, boxes and ligand sets for CDK20, PDIK1L, SBK2 and CDK2 are ready.
5. **Order compounds from Enamine and test them.** The library is plated, so the
   shortlist is purchasable as-is. See `REPORT.md` §6.

## Known false negatives and gotchas

- The Enamine CSV's **first line is Excel's `sep=,` hint, not the header** —
  `pd.read_csv` needs `skiprows=1` or every column collapses into one.
- **ATP fails the ligand filter** on every criterion (MW 507, cLogP −1.63,
  HBD 7, TPSA 279, RotBonds 8). Expected for a cofactor, but it means the redock
  control and the screen population are chemically unalike: the control
  validates geometry, not scoring for the screen set.
- **MASTL** reads as having no kinase-domain structure (32% coverage). UniProt
  gives its domain as 35-835 because of a large insert; the crystallised
  construct has the insert removed, so both halves are solved. It is correctly
  cut at stage 3 anyway, for 100% identity to GWL.
- **PLK5** is annotated with a truncated kinase domain (1-65) and is not a usable
  target.
- **FASTK** has no kinase-domain annotation at all and probably should not be in
  the export.
- **PRKY** and **NME2P1** have deleted UniProt entries (O43930, O60361) and
  cannot be checked.
- **GK3P, PDPK2P, PRPS1L1, NME2P1** are pseudogenes or retrogenes.
- **TRIO, KALRN, SPEG, OBSCN** are in the tier-A job file but were never
  pLDDT-screened, and their ~305 aa constructs are cut from 2986-7968 aa chains,
  so the trim is doing a lot of unverified work.

## Environment

`uv`-managed; `pyproject.toml`, `uv.lock` and `.python-version` are committed,
`.venv/` is not. Add packages with `uv add`, never bare `pip install`, and
restart the Jupyter kernel afterwards.

Note that `uv sync` prunes anything the lockfile does not list, so every
dependency must be declared — including `scipy`, which `meeko` imports but does
not declare, and `ipykernel`, which `playground.ipynb` needs.

See `CLAUDE.md` for the downstream conventions and the hard-won lessons: AF3
model QC bars, receptor and ligand preparation, pocket-detection settings for
P2Rank and fpocket, the Vina commands, the RMSD conventions, and the environment
gotchas.
