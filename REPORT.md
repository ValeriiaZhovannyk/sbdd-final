# Finding and modelling a contraceptive target from scratch

### Structure-based screening against TSSK6, a testis-restricted kinase with no solved structure

**Valeriia Zhovannyk**<sup>1,2</sup>, **Yelyzaveta Fisun**<sup>1</sup>, and **Uliana Krektun**<sup>1</sup>

<sup>1</sup>Kyiv School of Economics, Kyiv, Ukraine
<sup>2</sup>Enamine Biology, Kyiv, Ukraine

---

## Abstract

Roughly a third of the human kinome is understudied, and the structure-based
route to those proteins is blocked at the first step: no experimental structure
means no receptor to dock into. Co-folding methods now predict a protein
together with its ligand, which appears to remove that barrier — but for a
target with no crystal there is also nothing to check the prediction against.

We ran a complete structure-based drug design pipeline against **TSSK6**
(testis-specific serine/threonine kinase 6), selected from 186 Tdark/Tbio
kinases in Pharos by an auditable eight-stage filter, and carried **CDK2**
through every identical step as a positive control because it is solved with
ATP and Mg<sup>2+</sup> (PDB 1HCK). AlphaFold3 co-folding reproduced the CDK2
crystal ligand to **0.39 Å** and its four catalytic contacts to within 0.1 Å.
The same control showed AutoDock Vina's search finding the correct pose but its
scoring function ranking it **7th of 9**, with the whole ensemble spanning
0.34 kcal/mol — inside Vina's own error.

We then screened 10,694 lead-like Enamine kinase hinge binders against the
TSSK6 model (114.9 core-hours) and re-scored the top 1% (107 compounds) by
Boltz-2 co-folding with affinity prediction. The two methods agree on the
binding **site** (residue-overlap Jaccard 0.38) and on essentially nothing
else: **1 of 107** poses falls within 2 Å, and the score rankings are
uncorrelated (Spearman ρ = −0.11, p = 0.26). Boltz-2 is confident about every
pose (ligand ipTM 0.92) while assigning no compound a binder probability above
**0.34** against a 0.5 decision threshold.

We therefore report **no hits**. What the work delivers instead is a shortlist,
a quantified account of where the pipeline fails, and the demonstration that
the failure is in scoring rather than in structure prediction or conformational
search. The single compound on which both methods converge, **Z1872877364**, is
Vina's 106th-ranked molecule of 10,694 — which is the control's lesson
reappearing in real screening data, without a crystal needed to see it.

---

## 1. Introduction

The Illuminating the Druggable Genome (IDG) programme classifies human proteins
by how much is known about them. Its darkest tier, **Tdark**, covers proteins
with essentially no literature, no chemical probe, and no structure [1]. The
kinome is well represented there: of 98 human protein kinases in our Pharos
export, **69 have no experimental structure covering the kinase domain**, and
every Tdark kinase in the set is among them.

That absence is self-reinforcing. Structure-based design needs a receptor;
without one, a target is skipped, nothing is published about it, and it stays
dark. Breaking the cycle requires a structure that does not come from a
crystallographer.

AlphaFold3 [2] and Boltz-2 [3] can now predict a protein **together with a
bound ligand** rather than as an apo monomer, which is what a docking campaign
actually needs — an ATP site modelled in its holo-like conformation. This
appears to remove the barrier entirely.

The difficulty is epistemic rather than technical. For a target selected
*because* it has no structure, there is by construction nothing to validate the
prediction against. A docking result and a co-folded pose can agree perfectly
and both be wrong, and nothing in that target's own data distinguishes the two
cases. Any honest pipeline against a dark target therefore has to carry a
**solved protein through the identical procedure**, so that at least one point
in the workflow is anchored to experiment.

**TSSK6** is a good test of the idea. It is a testis-restricted kinase required
for male fertility — knockout mice are sterile with normal viability [4] — which
makes it a credible non-hormonal male contraceptive target: the therapeutic goal
is inhibition, and the tissue restriction means an inhibitor has little to act
on elsewhere [5]. It has no solved kinase-domain structure.

---

## 2. Objectives and Aims

**Objective.** Determine whether a structure-based screening campaign can be run
end to end against an understudied kinase with no experimental structure, and
establish which steps of that campaign can be trusted.

**Aims:**

1. Select a target from the dark kinome by explicit, auditable criteria rather
   than convenience, separating structural validity from biological validity.
2. Build a holo-like receptor by ATP + Mg<sup>2+</sup> co-folding and assess it
   at the ATP site specifically, not by global confidence scores.
3. **Anchor the pipeline to experiment** by running a solved kinase (CDK2 /
   1HCK) through every identical step.
4. Confirm the predicted pocket independently, using methods that never saw the
   ligand.
5. Screen a lead-like, pocket-appropriate ligand set and re-score the best
   compounds with an orthogonal, physically unrelated method.
6. State clearly which conclusions the evidence supports — and which it does
   not.

---

## 3. Methodology

Every stage writes a CSV to `results/`, so each number in this report traces to
the script that produced it. Each figure is regenerated from those CSVs.

### 3.1 Target selection

Pharos [1] was queried with two filters only — Target Development Level ∈
{Tdark, Tbio} and IDG Family = Kinase — giving **186** human kinases. Earlier,
narrower queries (PANTHER class, GO ATP-binding, glioblastoma association) were
deliberately dropped: the disease filter in particular was not supported by Open
Targets for the genes it surfaced, so it was acting as a filter rather than a
hypothesis.

Successive stages (`scripts/`, one per step):

| Stage | Criterion | Tool |
|---|---|---|
| 1a | UniProt entry still active | UniProt REST [6] |
| 1b | Is a *protein* kinase | UniProt domain / keyword |
| 1c | No PDB entry covering **≥ 50%** of the kinase domain | UniProt PDB xrefs |
| 2 | Catalytic competence | motif scan vs annotations |
| 3 | < 60% identity to any solved human kinase | Biopython `PairwiseAligner` |
| 4 | ATP-site confidence pre-screen | AlphaFold DB pLDDT |
| 5 | Biology triage | manual curation |

Three of these need comment because the obvious implementation is wrong.

**`n_pdb == 0` is not the right structure test.** OBSCN has 25 PDB entries and
KALRN 13, all covering Ig/FN3/DH/PH domains with nothing on the kinase domain.
Chain ranges were parsed from each cross-reference and an entry counted only if
it covered at least half the annotated kinase domain.

**A substring search for "HRD" is worthless.** It matches by chance outside the
domain and misses real variants. Motifs were searched inside the annotated
kinase domain with deliberately loose patterns and a spacing requirement
(catalytic Asp; DFG-type Asp 10–45 residues downstream; β3 Lys and G-loop ≥ 50
and ≥ 60 residues upstream). Real catalytic loops in this set include HLD, HSD,
HAD, **YRD** and LLD; DFG is frequently DFN, DLE, DLG or DWG.

**"No structure" is not "no template."** Each candidate's kinase domain was
aligned against all 355 solved human protein kinases. The highest-novelty Tdark
hits turned out to be retrogenes of solved kinases — PDPK2P 99.6% identical to
PDPK1, CSNK2A3 98.6% to CSNK2A1 — which have no literature *precisely because
they are duplicates*. Cut at 60% identity.

Stage 5 is a **manual curation**, not a computation. Its hard gates are
therapeutic directionality (an ATP-competitive inhibitor reduces activity, so
the disease must be driven by excess activity) and catalytic dependency.

### 3.2 Structure prediction and quality control

Five AlphaFold Server jobs, each one protein chain + `CCD_ATP` + 1 `MG`:
TSSK6, CDK20, PDIK1L, SBK2 as targets, and **CDK2 as benchmark**.

Models were judged **at the pocket**, not globally: mean pLDDT of protein atoms
within 4.5 Å of ATP (bar 80), ligand ipTM, clashes, hinge hydrogen bonds,
catalytic Lys to phosphate, DFG Asp to Mg<sup>2+</sup>. A long disordered tail
depresses global pTM without affecting the ATP site, so a collapsed grade
misranks models.

Receptors were prepared with gemmi and RDKit: ATP and Mg<sup>2+</sup> stripped,
low-confidence termini trimmed by one rule (walk in while mean pLDDT < 70), and
the co-folded ATP written back out as a reference ligand. PDBQT files and
docking boxes came from one Meeko call (`--box_enveloping`, padding 8).

### 3.3 Pocket detection

Two independent engines, run on apo receptors containing **zero HETATM
records**: **P2Rank 2.5.1** [7] with the `alphafold` configuration, and
**fpocket 4.2.2** [8], ranked by Druggability Score rather than its default
`Score` order.

Pocket detection is **not** used to place the docking box — the co-folded ATP
does that. Its role is an unbiased check: does a method that never saw the
ligand rank the ATP site first?

### 3.4 Ligand library

The Enamine Kinase Hinge Binders library (24,000 compounds) was prepared with
RDKit: ETKDGv3 embedding and MMFF94 minimisation (the delivered SDF is 2D), 138
salts desalted to the largest fragment, and one stereoisomer chosen
deterministically for the **8,730 compounds (36%) with an unassigned
stereocentre**. 23,956 of 24,000 built successfully.

A shared lead-like filter (HBD 1–3, cLogP 1.0–4.5, logS > −5.0, TPSA 50–120,
rotatable bonds ≤ 8, desalted MW 250–500) kept **10,705**; requiring a 3D
structure to actually exist brought this to **10,694**. Meeko converted all
10,694 to PDBQT with zero failures.

### 3.5 Docking, screening and re-scoring

AutoDock Vina 1.2.5 [9,10]. The ATP redock control ran at exhaustiveness 32 with
9 modes; the production screen at exhaustiveness 8, 3 modes, `--cpu 1` per
ligand parallelised across ligands, seed 42 — `--cpu 1` matters because Vina's
seed only reproduces for a fixed binary *and* thread count.

The ATP redock control docks into the AlphaFold3 apo model and uses the crystal
only as the RMSD reference, so by construction it cannot separate an error in
the scoring function from an error in the receptor. A second control arm was
therefore added: 1HCK's protein was superposed onto the model on the 22 pocket
CA atoms, prepared with the identical Meeko recipe, and the same ATP redocked
into it **using the same box file** — asserted equal rather than assumed, so the
receptor is the only variable. Both arms were run here at `--cpu 1`, including a
re-run of the published model arm, because comparing a fresh run against a
stored one would have reintroduced thread count as a second variable.

The top 1% by Vina score (**107 compounds**) were co-folded with Boltz-2 [3]
(`--use_potentials`, 5 affinity samples, seed 42) and compared to the Vina poses
by symmetry-aware **in-place** RMSD. Affinity was separately characterised with
PRODIGY-LIG 1.1.4 [11].

Two measurement conventions carry real weight:

- **In-place RMSD, never `GetBestRMS`.** Both are symmetry-aware, but
  `GetBestRMS` *aligns* the probe onto the reference first, deleting exactly the
  placement error a docking RMSD exists to report.
- **Two superposition frames, with the ligand measured in the pocket frame.**
  Global CA RMSD across the 107 Boltz models runs to 7.32 Å; in the pocket frame
  (27 CA within 4.5 Å of the co-folded ATP, defined once) it runs to 2.83 Å at
  the same median of 0.80 Å. Quoting the global number would let a shifted loop
  elsewhere contaminate a figure that is meant to be about the pose.

---

## 4. Results

### 4.1 Selection: 186 kinases to one target

![Selection funnel](results/figures/poster_figures/fig01_selection_funnel.png)

**Figure 1.** The eight-stage funnel, one bar per stage, each traceable to its
own CSV. 186 Pharos kinases → 5 approved AlphaFold3 jobs.

The two filters that removed the most were structural redundancy (60% identity)
and the biology triage. These disagree sharply with Pharos's own Novelty score:
both tier-1 genes (TSSK6, CDK20) have unremarkable Novelty, while the
highest-Novelty entries were retrogenes. **Novelty measures absence of
literature, not target quality**, and ranking on it would have missed both.

The biology stage also removes what the structural stages liked best — PKDCC was
the most structurally distinct candidate in the set at 14.9% identity, and fails
on loss-of-function skeletal dysplasia.

![Why TSSK6](results/figures/poster_figures/fig09_why_tssk6.png)

**Figure 2.** The scorecard behind the target choice. TSSK6 wins no individual
metric — SBK2 models better, CDK20 scores more druggable — but it is the only
candidate that **fails nothing**. This is why the panel is a scorecard rather
than a three-metric comparison: an earlier version implied TSSK6 was best at
each, which it is not.

### 4.2 The benchmark: co-folding reproduces a crystal

![CDK2 benchmark](results/figures/poster_figures/fig03_benchmark_1hck.png)

**Figure 3.** CDK2 model_0 against PDB 1HCK in two superposition frames. ATP
RMSD **0.39 Å** in the pocket frame; the two frames agree to 0.01 Å, so the fold
is not being used to conceal a misplaced ligand.

![CDK2 overlay](results/figures/poster_figures/panel2_cdk2_benchmark_overlay.png)

**Figure 4.** The same result in three dimensions. Translucent grey is the 1HCK
crystal ATP and Mg<sup>2+</sup>; solid blue is the AlphaFold3 co-folded model,
already in the crystal frame — **nothing is superposed in the viewer**, because
re-fitting would flatter the agreement. Lys33, Leu83 and Asp145 are the
contacts quoted in the text. Rendered by
`results/figures/poster_figures/chimerax/02_cdk2_benchmark.cxc`.

Contacts reproduce the crystal to within 0.1 Å: ATP N1 to Leu83 N 3.27 vs 3.28 Å;
N6 to Glu81 O 2.84 vs 2.79 Å; Lys33 NZ to phosphate 2.86 vs 2.91 Å; Asp145 to
Mg<sup>2+</sup> 2.19 vs 2.10 Å. Across five seeds the pocket-frame ATP RMSD is
0.39, 0.40, 0.47, 0.40, 0.40 Å — not a lucky draw.

**This is a recall test, not a blind prediction.** 1HCK was deposited in 1996,
and AlphaFold Server ran with structure templates enabled, pulling four CDK2 holo
entries (6Q4G, 1OIT, 6GUE, 2IW8 — not 1HCK, and templates supply protein
coordinates only, not the ligand). 0.39 Å is an **upper bound** on what to expect
for the unsolved targets. It remains the right benchmark because the four real
targets were templated identically, from homologous kinases, with four hits each.

![Pocket side chains](results/figures/poster_figures/fig14_pocket_sidechains.png)

**Figure 5.** What the benchmark does *not* cover. Over the same 22 pocket
residues the backbone agrees to **0.36 Å** while the **side chains sit 0.97 Å
apart**, led by Thr14 (1.99 Å), Phe82 (1.82 Å) and Glu81 (1.52 Å) — the last two
being the hinge pair that reads the adenine.

**The agreement is in the ligand and the backbone, and that distinction turns
out to matter.** Pocket pLDDT, ATP RMSD and CA RMSD are all blind to side-chain
placement, so a model can pass every quality check in this work and still differ
by 1–2 Å exactly where a scoring function is most sensitive. Section 4.5 shows
that this residual, and not the scoring function, is what breaks the docking
ranking. A three-dimensional companion to this panel — the same 22 residues,
crystal against model, with Thr14, Phe82 and Glu81 drawn solid — is rendered by
`results/figures/poster_figures/chimerax/04_cdk2_pocket_sidechains.cxc`.

### 4.3 Model quality and the TSSK6 receptor

![Model quality](results/figures/poster_figures/fig02_model_quality.png)

**Figure 6.** Pocket pLDDT before and after terminal trimming, against the bar
of 80. **CDK20 is the story**: 79.8 → 85.3, because its disordered C-terminal
tail reached *into* the ATP site (Arg305 at 2.8 Å, His319 at 2.72 Å, both at
pLDDT 37) and those atoms were being counted in the pocket mean. Its catalytic
geometry was never in question.

![TSSK6 model](results/figures/poster_figures/panel1b_tssk6_atp_site.png)

**Figure 7.** The TSSK6 model with its co-folded ATP and the pocket surface.
Ala93 and Glu91 are the hinge pair — Ala93 N–H donates to the adenine N1
position, Glu91 backbone C=O accepts from N6. Both were measured, not assumed.
Rendered by `chimerax/01_tssk6_pocket.cxc`.

![TSSK6 ATP site detail](results/figures/poster_figures/panel1c_tssk6_atp_hbonds.png)

**Figure 8.** Detail of the same site: ATP hydrogen bonds (gold) and
Mg<sup>2+</sup> coordination (green) in the co-folded model. This pose, not any
docking result, defines the screening box via `--box_enveloping`.

![Seed consistency](results/figures/poster_figures/fig06_seed_consistency.png)

**Figure 9.** The box and the comparison reference both rest on `model_0`, so
seed dependence was checked. Adenine is reproducible everywhere (≤ 0.53 Å) —
but the **triphosphate moves up to 3.32 Å even with Mg<sup>2+</sup> present**,
which is an independent reason to judge the adenine first.

### 4.4 Pocket detection confirms the site

![Pocket detection](results/figures/poster_figures/fig04_pocket_detection.png)

**Figure 10.** P2Rank ranks the ATP site **first in all five** targets, and
recovers the CDK2 contact set perfectly (recall 1.00). fpocket *locates* the
site in all five (recall 0.85–1.00) but **ranks** it first in only three.

Separating "locates it" from "ranks it first" matters. fpocket's default pocket
numbering is its `Score` order, which is not a druggability ranking and buries
the ATP site at 19th–22nd; ranked by Druggability Score it is first in three.
Report which ranking is used.

The second opinion earned its place by identifying **PDIK1L as independently the
weakest target on both methods**. There is a structural reason the pocket pLDDT
could not see: PDIK1L has four residues at pLDDT 44–54 sitting 6.0–7.5 Å from
the ligand — *outside* the 4.5 Å pocket cut, so its pocket pLDDT of 87.1 reads
clean while the pocket rim does not.

### 4.5 The control breaks the ranking — and the receptor is why

![Search vs ranking](results/figures/poster_figures/fig05_search_vs_ranking.png)

**Figure 11.** The headline result, with its own control as the bottom row.
Every target has a correct pose somewhere in Vina's ensemble (adenine
0.34–1.12 Å), but only three of five have it ranked first. The sixth row repeats
CDK2's redock with a receptor built from the 1HCK crystal — same ligand, same
box file, same reference — and the top-scored pose comes in at 0.38 Å. The
mis-ranking travels with the receptor, not with the scoring function; Figure 12
gives that result at both search strengths and §4.2 gives the mechanism.
*Caveat carried by the bottom row:* redocking ATP into its own cognate crystal
is self-docking, the most forgiving case, and this is one protein with one
ligand.

On CDK2, where the crystal settles it:

| Comparison | Whole | Adenine |
|---|---|---|
| AF3 co-fold vs crystal | **0.39** | 0.23 |
| Vina **top-scored** vs crystal | 2.42 | **2.84 — fails the 2 Å bar** |
| Vina best-by-adenine (pose 4/9) | 1.97 | **0.34** |
| Vina best-by-whole (pose 7/9) | **0.42** | 0.39 |

Two of nine poses have essentially correct adenine, at ranks 4 and 7, while the
top-ranked pose sits 2.84 Å out — and the nine-pose ensemble spans 0.34 kcal/mol,
inside Vina's own error, so the ranking here is effectively noise.

This is not an abstract caveat. CDK20's agreeing pose ranks **dead last of
nine**; without the control that would have been written up as co-folding and
docking disagreeing, when it is the same ranking failure.

**But a redock into a predicted receptor cannot say whose failure it is**, and
the obvious reading — that Vina's scoring function is at fault — turns out to be
wrong. Repeating the redock with the only change being a receptor built from
1HCK itself:

![Receptor vs scoring](results/figures/poster_figures/fig13_receptor_vs_scoring.png)

**Figure 12.** Same ligand, same box file, two receptors.

| Receptor | Exhaustiveness | Top-ranked pose, adenine | Correct pose in ensemble | Its rank |
|---|---|---|---|---|
| AlphaFold3 model | 32 | 2.92 Å — fails | 0.34 Å | 4 of 9 |
| **1HCK crystal** | 32 | **0.38 Å — passes** | 0.33 Å | 4 of 9 |
| AlphaFold3 model | 8 | 2.83 Å — fails | 0.37 Å | 2 of 3 |
| **1HCK crystal** | 8 | **0.45 Å — passes** | 0.45 Å | 1 of 3 |

The last two columns are the *closest* pose in the ensemble and where the score
put it; they barely move between receptors, which is the point — the search was
never the problem. What changes is the first column, the pose a screen would
actually take.

**Given a crystal receptor, Vina ranks the correct pose first — at both search
strengths.** The failure is not primarily in the scoring function but in the
1–2 Å of side-chain placement documented in §4.2: Thr14, Phe82 and Glu81 are
enough to invert the ordering, while the backbone and the co-folded ligand both
look excellent.

Two caveats belong with this, not under it. Redocking ATP into its own cognate
crystal is **self-docking**, the most forgiving test in the docking literature,
so some of the crystal arm's success is the easiness of the test; and this is
one protein with one ligand, so the direction is unambiguous but the magnitude
is not transferable.

A related hypothesis — that the production screen's larger box and lower
exhaustiveness had under-powered the search — was tested and **refuted**. At
screen settings CDK2 still finds the crystal pose (0.37 Å, rank 2 of 3) and
TSSK6 recovers its co-folded ATP at 0.97 Å ranked first. Search strength is not
the problem.

### 4.6 Library and screen

![Library funnel](results/figures/poster_figures/fig07_library_funnel.png)

**Figure 13.** 24,000 compounds to 10,694 screened. The right-hand panel is an
honest null result: the per-target size cap derived from pocket volume changes
the set by only 1.4% (10,541–10,694), because the library is already narrowly
lead-like. The mechanism is kept because it is correct, not because it shaped
the screen — and the report should not imply five tailored sets.

The screen docked all 10,694 compounds with zero failures in **114.9
core-hours** — about half the 222 core-hours estimated from a four-ligand smoke
test, a reminder that small timing samples with wide spread give order of
magnitude, not schedule. Scores span −11.010 to −5.010 (median −7.999); the top
1% cutoff is −9.852.

### 4.7 Boltz-2 re-scoring: same site, different pose, no shared ranking

![Vina vs Boltz](results/figures/poster_figures/fig10_vina_vs_boltz.png)

**Figure 14.** Left: Vina score against Boltz-2 predicted pIC₅₀ for the 107
re-scored compounds — a shapeless cloud, Spearman **ρ = −0.11, p = 0.26**. The
caveat in red travels with the result: these are the top 1% only, so the Vina
scores span 1.16 kcal/mol, *inside Vina's own error*. This is a
**range-restricted** correlation and cannot show the methods disagree in
general, only that Vina's ordering within the shortlist carries nothing Boltz
recognises. Right: what Boltz-2's affinity does track — **ligand size**
(ρ = +0.30, p = 0.002), where Vina's score does not (−0.05).

![Binder probability](results/figures/poster_figures/fig11_boltz_binder_probability.png)

**Figure 15.** Boltz-2 reports two things that point in opposite directions.
Left: the binary binder probability against its 0.5 decision line — **not one of
the 107 clears it** (max 0.34, median 0.11). The axis is drawn full 0–1 on
purpose; rescaling to the data would hide the gap that *is* the finding. Right:
ligand ipTM, median **0.92**. Boltz-2 is confident about *where* each ligand
sits while being unconvinced that it binds at all.

![Pose agreement](results/figures/poster_figures/fig12_pose_agreement.png)

**Figure 16.** Left: ligand RMSD between Vina's best of three modes and the
Boltz-2 complex — **1 of 107 within 2 Å**, median 5.9 Å. Best-of-ensemble is
used rather than top-scored, for the reason the CDK2 control established, and it
still fails. Right: the same RMSD against binding-site residue overlap. Jaccard
median 0.38, a median 9 of 16 contact residues shared. Both methods find the ATP
site; neither agrees on how the ligand lies in it.

These geometry numbers reproduce an earlier, independent implementation exactly
(centroid distances 2.01/6.14/6.60/4.06/2.70 Å and Jaccard
0.591/0.240/0.273/0.400/0.609 for the first five compounds), computed with
different libraries and a different residue-matching strategy. That agreement is
the only reason an earlier RMSD bug in this project was caught.

**The hinge is weak.** Only 50 of 107 Boltz-2 poses make the Ala93 N–H contact,
**5** make the Glu91 C=O contact, and **3** make both (3.5 Å cut). For a library
Enamine pre-selected as hinge binders, this is a poor result and belongs in the
conclusions rather than a footnote.

### 4.8 The one compound where the methods converge

![The hit](results/figures/poster_figures/panel3_hit_vina_vs_boltz.png)

**Figure 17.** **Z1872877364** — blue is Vina's top-scored pose, pink is the
Boltz-2 co-folded pose, carried into the receptor frame over the 27 pocket CA
atoms and re-measured to 1.94 Å before rendering. Neither pose was moved to
improve the picture. Rendered by `chimerax/03_hit_vina_vs_boltz.cxc`.

```
COc1ccccc1-c1noc(C2CCN(Cc3ccc4cn[nH]c4c3)CC2)n1
```

| Measure | Value | Rank of 107 |
|---|---|---|
| Vina score | −9.856 kcal/mol | **106** |
| Ligand efficiency (Vina) | 0.34 kcal/mol per heavy atom | — |
| **Ligand RMSD, Vina vs Boltz-2** | **1.94 Å** (Vina's top-scored mode) | **1** |
| **Pocket overlap (Jaccard)** | **0.714** — 15 of 17 residues | **1** |
| Ligand centroid distance | 1.02 Å | — |
| Boltz-2 ligand ipTM | 0.944 | 21 |
| Boltz-2 predicted pIC₅₀ | 5.31 (IC₅₀ ≈ 4.9 µM) | 51 |
| Boltz-2 binder probability | **0.110** | 58 |
| Hinge Ala93 N–H | **3.01 Å ✓** | — |
| Hinge Glu91 C=O | 3.83 Å ✗ | — |
| Unassigned stereocentres | **0** | — |

A methoxyphenyl-oxadiazole linked through piperidine to an indazole — the
indazole being a conventional hinge-binding motif. It tops both agreement
measures while sitting second from last in the score ranking. **If the shortlist
had been cut at the top 50, it would have been discarded.**

### 4.9 Affinity prediction does not rescue the ranking

![PRODIGY-LIG](results/figures/poster_figures/fig08_prodigy_pose_insensitivity.png)

**Figure 18.** PRODIGY-LIG run on five CDK2–ATP complexes differing only in the
ATP pose spans **0.20 kcal/mol in total**, and the top-scored and closest Vina
poses differ by **0.00** despite sitting 2.4 Å apart. PRODIGY-LIG
*characterises* a complex believed to be correct; it cannot rank poses. The
predicted 25–35 µM is the right order for ATP on a cyclin-free monomeric kinase,
which is a plausibility check on magnitude, not a validation — there is no
matched experimental value, since published affinities are for the
CDK2–cyclin A complex with a different probe.

---

## 5. Discussion

**Structure prediction is no longer the bottleneck for the ligand pose — but it
is still the bottleneck for the side chains that scoring depends on.** This is
the result we did not expect. AlphaFold3 placed ATP to 0.39 Å with contacts
correct to 0.1 Å, and both pocket-detection methods independently recovered the
site; on every metric this work reports, the model is excellent. Yet the same
pocket's side chains sit 0.97 Å from the crystal's, and swapping the predicted
receptor for the experimental one is sufficient to turn a mis-ranked redock into
a correctly ranked one. The failure that looked like a scoring-function failure
was substantially a receptor failure, and nothing in our quality control could
see it.

Every downstream failure here is still a *ranking* failure — Vina could not
identify its own correct pose, Boltz-2's affinity does not correlate with
Vina's, and PRODIGY-LIG moves 0.00 kcal/mol across poses 2.4 Å apart — but the
cause is now split between the scoring functions and the receptors they score
in. The dark-kinome barrier has moved from "we have no receptor" to "our
receptor is right in every way we know how to measure and still wrong enough to
change the answer."

The practical consequence is a gap in standard practice: **a co-folded model is
routinely validated on ligand RMSD and backbone agreement, and then used as a
rigid docking receptor, where side-chain placement is what the scoring function
actually reads.** Flexible-side-chain docking, ensemble docking over several
seeds, or co-folding each ligand individually would each address this; none was
in the original plan, because nothing in the benchmark suggested it was needed.

**The negative result is the deliverable, and it is only statable because of the
controls.** Without CDK2 we would have reported four plausible-looking redocks;
with it, we can say that a correct pose being present in an ensemble and a
correct pose being ranked first are different events with different frequencies.
Without Boltz-2 we would have reported a ranked hit list; with it, we can say
that ranking is not reproducible across scoring functions. The compound on which
both methods converge being ranked 106th of 10,694 is the sharpest form of that
statement.

**Three limitations constrain what can be claimed.**

*The ranking null is range-restricted.* The 107 compounds span 1.16 kcal/mol of
Vina score, inside Vina's own error. We can say Vina's ordering within the
shortlist carries no information Boltz-2 recognises; we cannot say the methods
disagree across the full dynamic range, and testing that would require
re-scoring a score-stratified sample rather than the top slice.

*Stereochemistry is unresolved for a third of the shortlist.* 8,730 of 24,000
library compounds have an unassigned stereocentre, and **35 of the 107** are
among them. Critically, `--use_potentials` did **not** fix this: the Boltz-2
input SMILES carry the same arbitrary configuration RDKit chose at preparation
time, fully specified with explicit `[C@@H]`/`[C@H]` tags, so the chirality
potential *enforced* that choice rather than resolving it. We verified this
rather than assuming it — reading the configuration back off all 107 predicted
structures reproduces the input SMILES exactly, every time. Those 35 compounds
are not nameable as specific enantiomers without a `--stereo all` re-dock.
Z1872877364 is not one of them.

*Boltz-2's affinity partly tracks ligand size* (ρ = +0.30 on heavy atoms), which
is why ligand efficiency is reported alongside. The correlation between the two
efficiency measures (ρ = +0.57) looks like method agreement and is mostly their
shared 1/heavy-atom denominator — a trap worth naming.

**On the weak hinge engagement.** That only 3 of 107 poses make both canonical
hinge contacts, in a library sold as hinge binders, admits two readings: the
poses are wrong, or these compounds genuinely engage the TSSK6 hinge poorly
because the library was designed against the chemotypes of well-studied kinases.
Our data cannot separate these, and the honest position is that both remain
open. It does, however, suggest that a library selected on the *predicted TSSK6
pocket* would be a better starting point than a generic kinase library.

---

## 6. Conclusions and Perspectives

### Conclusions

1. **A complete structure-based campaign against a structureless target is
   feasible.** Target selection, co-folding, pocket confirmation, library
   preparation, a 10,694-compound screen and orthogonal re-scoring all ran to
   completion in 114.9 core-hours on commodity hardware, with no GPU.
2. **Co-folding is accurate enough to screen against, with one qualification** —
   0.39 Å on the benchmark and both pocket methods independently confirming the
   site, but pocket side chains 0.97 Å from the crystal's, which no metric here
   reports.
3. **Ranking is where the pipeline fails**, quantifiably and at three
   independent points — and the benchmark shows the receptor is responsible for
   at least part of what looked like a scoring-function failure. Given a crystal
   receptor, Vina ranks the correct pose first.
4. **We report no hits.** 107 compounds were re-scored; none is called a binder
   by Boltz-2, 1 of 107 has a pose both methods agree on, and only 3 make the
   full hinge pair. What exists is a shortlist with a measured confidence
   attached.
5. **A positive control is not optional for a dark target.** It is the only
   component that converts "the methods agree" into a statement about accuracy.

### Perspectives

The natural next step is to stop arguing about rankings and **get experimental
numbers**, which is directly feasible here:

- **Order compounds from Enamine.** The screened library is a plated Enamine
  collection, so the shortlist is purchasable as-is rather than requiring
  synthesis. A sensible first order is ~30–50 compounds spanning the agreement
  axis rather than the score axis: the compounds both methods place consistently
  (led by Z1872877364), the compounds Vina ranks top but Boltz-2 places
  differently, and a size-matched decoy set. Because the methods disagree, this
  tests *which* selection criterion enriches — which no amount of further
  computation can settle.
- **Run an HTS-format biochemical assay.** A kinase activity assay against
  recombinant TSSK6 would give the dose–response data the entire computational
  stack is trying to approximate, and would let the 2 Å agreement criterion be
  evaluated as a prospective filter.
- **ADME profiling of anything active.** Given the contraceptive indication, the
  requirements are unusual and strict: a non-hormonal male contraceptive must be
  reversible, orally available, and must not cross into off-target tissues.
  Early solubility, microsomal stability and permeability data would shape the
  series far more than another round of docking.
- **Re-dock the 35 ambiguous compounds with `--stereo all`**, and re-dock the
  shortlist at exhaustiveness 32–64 before committing to any purchase list.
- **Build a TSSK6-specific library.** The weak hinge engagement suggests that
  selecting compounds against the predicted pocket, rather than taking a generic
  kinase hinge-binder set, is where the next real gain lies.

---

## 7. References

1. Sheils TK, Mathias SL, Kelleher KJ, *et al.* TCRD and Pharos 2021: mining the
   human proteome for disease biology. *Nucleic Acids Research* 49(D1):D1334–D1346
   (2021).
2. Abramson J, Adler J, Dunger J, *et al.* Accurate structure prediction of
   biomolecular interactions with AlphaFold 3. *Nature* 630:493–500 (2024).
3. Passaro S, Corso G, Wohlwend J, *et al.* Boltz-2: towards accurate and
   efficient binding affinity prediction. Preprint (2025). See also Wohlwend J,
   *et al.* Boltz-1: democratizing biomolecular interaction modeling. *bioRxiv*
   (2024).
4. Spiridonov NA, Wong L, Zerfas PM, *et al.* Identification and characterization
   of SSTK, a serine/threonine protein kinase essential for male fertility.
   *Molecular and Cellular Biology* 25(10):4250–4261 (2005).
5. Salicioni AM, Gervasi MG, Sosnik J, *et al.* Testis-specific serine kinase
   protein family in male fertility and as targets for non-hormonal male
   contraception. *Biology of Reproduction* 103(2):264–274 (2020).
6. The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023.
   *Nucleic Acids Research* 51(D1):D523–D531 (2023).
7. Krivák R, Hoksza D. P2Rank: machine learning based tool for rapid and accurate
   prediction of ligand binding sites from protein structure. *Journal of
   Cheminformatics* 10:39 (2018).
8. Le Guilloux V, Schmidtke P, Tuffery P. Fpocket: an open source platform for
   ligand pocket detection. *BMC Bioinformatics* 10:168 (2009).
9. Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking
   with a new scoring function, efficient optimization, and multithreading.
   *Journal of Computational Chemistry* 31(2):455–461 (2010).
10. Eberhardt J, Santos-Martins D, Tillack AF, Forli S. AutoDock Vina 1.2.0: new
    docking methods, expanded force field, and Python bindings. *Journal of
    Chemical Information and Modeling* 61(8):3891–3898 (2021).
11. Vangone A, Schaarschmidt J, Koukos P, *et al.* Large-scale prediction of
    binding affinity in protein–small ligand complexes: the PRODIGY-LIG web
    server. *Bioinformatics* 35(9):1585–1587 (2019).
12. Schulze-Gahmen U, De Bondt HL, Kim SH. High-resolution crystal structures of
    human cyclin-dependent kinase 2 with and without ATP. *Journal of Medicinal
    Chemistry* 39(23):4540–4546 (1996). [PDB 1HCK]
13. Landrum G. RDKit: open-source cheminformatics. https://www.rdkit.org
14. Pettersen EF, Goddard TD, Huang CC, *et al.* UCSF ChimeraX: structure
    visualization for researchers, educators, and developers. *Protein Science*
    30(1):70–82 (2021).
15. Enamine Ltd. Kinase Hinge Binders Library, 24,000 compounds, plated format,
    catalogue version 2026-10-25.

---

*All figures are regenerated from committed CSVs in `results/` by
`scripts/make_figures.py`; structural panels are rendered by the ChimeraX
scripts in `results/figures/poster_figures/chimerax/`, whose inputs are written
by `scripts/export_poster_structures.py`. No number in this report is typed in
twice.*
