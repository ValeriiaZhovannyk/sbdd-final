# SBDD final project — context for Claude Code

## What this project is

A structure-based drug design pipeline run end to end against an understudied
human kinase that has no experimental structure. Course: Structure-Based Drug
Design (KSE). Deliverables include a written report and a poster; course Report
topic #2 is "Docking vs. Co-folding", which this pipeline feeds directly.

Pipeline:

1. Target selection from Pharos (IDG / Illuminating the Druggable Genome).
2. AlphaFold3 structure prediction, co-folded with ATP + Mg2+.
3. Pocket detection with PrankWeb.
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

## Where the project stands (2026-12-10)

Target selection is **finished**. AF3 has run on the approved queue and the
models have passed QC. See `README.md` for the full write-up with the selection
funnel; this file carries the conventions and the hard-won lessons.

Selection funnel: 186 Pharos targets -> 184 active -> 98 protein kinases -> 69
with no kinase-domain structure -> 67 with a usable domain annotation -> 39
catalytically competent -> 26 under 60% identity to a solved kinase -> **15**
biologically valid -> **5 approved AF3 jobs**.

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

**Next step:** receptor prep (strip ATP/Mg2+, trim low-confidence termini,
extract the ATP reference ligand, Meeko PDBQT + box), then the ATP redocking
control, then pocket detection as the unbiased cross-check.

Round-1 models (NEK3, NIM1K, STK32C) are still in `data/af3_models/` but are
**out of scope** — they came from the superseded narrower selection.

## Repo conventions

- Python environment is managed with **uv**. `pyproject.toml`, `uv.lock` and
  `.python-version` are committed; `.venv/` is not.
- Run things with `uv run python ...` or activate `.venv` first.
- Add packages with `uv add <pkg>`, never bare `pip install`. After adding a
  package, restart the Jupyter kernel — a running kernel does not see it.
- Dependencies in use: pandas, numpy, requests, gemmi, rdkit, meeko, scipy,
  biopython; ipykernel in the `dev` group. Also needed eventually: PRODIGY-LIG.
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
data/enamine/           Enamine library (gitignored — too large)
results/                CSV outputs of the selection and QC steps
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
  `fraction_disordered` 0.10. Its catalytic geometry is fine. Re-judge the pocket
  after trimming the disordered tail.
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

1. **Strip ATP and Mg2+** from the model before PrankWeb and before docking.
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

## Docking and validation

Positive control, run before any screening:

```bash
vina --receptor <tag>.pdbqt --ligand <tag>_ATP_ref.pdbqt --config <tag>.box.txt \
     --exhaustiveness 32 --num_modes 9 --seed 42 --out <tag>_ATP_redock.pdbqt
```

Score with `meeko.PDBQTMolecule` + `RDKitMolCreate`, then
`AllChem.GetBestRMS` against the reference SDF (symmetry-corrected, heavy atoms).

**How to read the control.** Judge the adenine and ribose first. The receptor
PDBQT has no Mg2+, so the triphosphate has nothing to chelate and splays out,
inflating whole-molecule RMSD even when the binding mode is right. Adenine
correctly on the hinge = pass. Also: Vina has no electrostatic term, so its
*score* for a 4-minus-charged ligand like ATP is meaningless. The control tests
geometry, not affinity.

The co-folded pose vs the Vina pose is the Report #2 comparison.

## Environment gotchas

- **NumPy 2 removed `ndarray.ptp`.** Use `np.ptp(arr, axis=0)`.
- gemmi: no `Chain.remove_residue`. Use `Structure.remove_ligands_and_waters()`.
- The `vina` PyPI package needs compilation and usually fails. Use the static
  binary from the AutoDock Vina GitHub releases, or conda-forge.
- MDPI, Wiley and ChEMBL's REST API block scripted access from some networks.
- AlphaFold Server has a daily job limit — check it before submitting a batch.
- **Never match the kinase symbols by prefix.** `CDK2` is a prefix of `CDK20`,
  and both are in the queue; see the warning under the approved-queue table.

## Pocket detection

Input method **Custom structure** (not "AlphaFold structure", which fetches from
AFDB by UniProt ID). Upload the apo PDB. Restrict to chains: `A`. Model:
**AlphaFold model with conservation** — the AlphaFold predictor interprets the
B-factor column as pLDDT, which is what AF3 files carry, and conservation adds
orthogonal evidence, since a kinase ATP site is the most conserved surface on
the protein. It is slower because it builds an MSA.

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
| **DoGSiteScorer** | druggability score 0-1, which P2Rank does not give | `proteins.plus`, free for academics |

Agreement across a geometric, an ML and a druggability method is a far stronger
claim than PrankWeb alone. Use the web server at `prankweb.cz` (now version 4)
only if the conservation feature is wanted, which the CLI needs extra setup for.

## Writing style for this repo

Short scripts that write a CSV to `results/` and print the table. One script per
selection step so the report can cite each stage. Avoid absolute paths: anchor
to the repo root by walking up to `pyproject.toml`, or rely on the notebook-root
setting.
