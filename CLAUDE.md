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

## Repo conventions

- Python environment is managed with **uv**. `pyproject.toml`, `uv.lock` and
  `.python-version` are committed; `.venv/` is not.
- Run things with `uv run python ...` or activate `.venv` first.
- Add packages with `uv add <pkg>`, never bare `pip install`. After adding a
  package, restart the Jupyter kernel — a running kernel does not see it.
- Dependencies in use: pandas, numpy, requests, gemmi, rdkit, meeko.
  Also needed eventually: a PRODIGY-LIG install.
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

Screen out pseudokinases. The working script searches for kinase motifs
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

### 4. Remaining filters

- Brain expression (Human Protein Atlas / GTEx), if the neuro framing is kept.
- pLDDT at the ATP-site residues from the AlphaFold DB model (free, before
  running AF3).
- PrankWeb on the handful of survivors.

## AlphaFold3 inputs

`scripts/make_af3_inputs.py` reads `results/af3_candidates.csv`, applies the
construct rules below and writes `results/af3_jobs.csv` plus the job file.
Round-2 shortlist (`KEEP`): PDIK1L, SBK2, NRK (Tdark) and PSKH1, TSSK4, NEK11
(highest-novelty tier-A Tbio) — 7 jobs, 2396 residues.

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

## PrankWeb settings

Input method **Custom structure** (not "AlphaFold structure", which fetches from
AFDB by UniProt ID). Upload the apo PDB. Restrict to chains: `A`. Model:
**AlphaFold model with conservation** — the AlphaFold predictor interprets the
B-factor column as pLDDT, which is what AF3 files carry, and conservation adds
orthogonal evidence, since a kinase ATP site is the most conserved surface on
the protein. It is slower because it builds an MSA.

Success criterion: the top-ranked pocket overlaps the co-folded ATP position and
the catalytic residues. If a surface groove outranks it, suspect a disordered
region creating a false pocket.

## Writing style for this repo

Short scripts that write a CSV to `results/` and print the table. One script per
selection step so the report can cite each stage. Avoid absolute paths: anchor
to the repo root by walking up to `pyproject.toml`, or rely on the notebook-root
setting.
