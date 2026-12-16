# Report figures

Everything `REPORT.md` embeds, in one folder. Two kinds of image live here and
they are regenerated in different ways.

## 1. Plots — `fig01` … `fig14`

Matplotlib panels, all built from committed CSVs in `results/` by
`scripts/make_figures.py`, so they cannot drift from the audit trail:

```bash
uv run python scripts/make_figures.py
```

They are copies of the canonical files one level up in `results/figures/`; that
folder's own README says what each one is for. Copies live here so the report
has a single image folder, as asked. **If a figure changes, re-run the script
and copy it here again** — nothing syncs automatically.

| File | Report figure | Shows |
|---|---|---|
| `fig01_selection_funnel.png` | 1 | 186 Pharos kinases → 5 AF3 jobs |
| `fig09_why_tssk6.png` | 2 | the scorecard behind picking TSSK6 |
| `fig03_benchmark_1hck.png` | 3 | CDK2 model vs 1HCK, two frames |
| `fig14_pocket_sidechains.png` | 5 | backbone agrees 0.36 A, side chains 0.97 A |
| `fig13_receptor_vs_scoring.png` | 12 | crystal receptor ranks the correct pose first |
| `fig02_model_quality.png` | 6 | pocket pLDDT before/after trimming |
| `fig06_seed_consistency.png` | 9 | adenine reproducible, triphosphate not |
| `fig04_pocket_detection.png` | 10 | P2Rank and fpocket on the ATP site |
| `fig05_search_vs_ranking.png` | 11 | search succeeds; ranking fails in a predicted receptor and comes right in a crystal one |
| `fig07_library_funnel.png` | 13 | 24,000 → 10,694 screened |
| `fig10_vina_vs_boltz.png` | 14 | the two scores do not correlate |
| `fig11_boltz_binder_probability.png` | 15 | confident poses, no binders |
| `fig12_pose_agreement.png` | 16 | 1 of 107 poses within 2 Å |
| `fig08_prodigy_pose_insensitivity.png` | 18 | PRODIGY-LIG cannot rank poses |

## 2. Structural panels — `panel1` … `panel4`

Rendered by the ChimeraX scripts in `chimerax/`, from coordinate files in
`structures/`. **Two steps, in order:**

```bash
uv run python scripts/export_poster_structures.py       # writes structures/
cd results/figures/poster_figures/chimerax
for f in *.cxc; do chimerax --offscreen --exit "$f"; done
```

| File | Report figure | Script |
|---|---|---|
| `panel1a_tssk6_overview.png` | — (spare) | `01_tssk6_pocket.cxc` |
| `panel1b_tssk6_atp_site.png` | 7 | `01_tssk6_pocket.cxc` |
| `panel1c_tssk6_atp_hbonds.png` | 8 | pre-existing render, kept as delivered |
| `panel2_cdk2_benchmark_overlay.png` | 4 | `02_cdk2_benchmark.cxc` |
| `panel3_hit_vina_vs_boltz.png` | 17 | `03_hit_vina_vs_boltz.cxc` |
| `panel4_cdk2_pocket_sidechains.png` | — (not yet rendered) | `04_cdk2_pocket_sidechains.cxc` |

### Conventions these scripts follow

- **Nothing is superposed in the viewer.** Both overlay panels open files that
  were already placed in a common frame by a script that *measured* the
  agreement while doing so. Re-fitting in ChimeraX would flatter the result and
  the picture would stop showing the number the report quotes.
- `export_poster_structures.py` **re-measures the exported coordinates** and
  refuses to write them if the RMSD disagrees with
  `results/boltz_vina_comparison.csv` by more than 0.01 Å. The panel and the
  table cannot drift apart silently.
- **Colour follows the entity**, as in the plots: TSSK6 blue `#257de0`, Boltz-2
  pink `#db7093`, and **CDK2 neutral grey** everywhere because it is a control,
  not a fifth target.
- **`camera ortho` crashes offscreen rendering** on this ChimeraX build
  (`OffScreenRenderingContext` has no `stereo` attribute). Do not add it back.
- **Render and look at the image before trusting it.** Every panel here needed
  at least one pass: the first versions were zoomed out to the whole protein,
  had labels colliding, and in the benchmark panel drew the two ATP copies
  opaque, so a 0.39 Å agreement looked like a single molecule.

## `structures/`

Coordinate inputs for the panels, written by `scripts/export_poster_structures.py`.
Two are copies (`1hck.cif`, `cdk2_model_0_on_1hck.cif`, `TSSK6_apo.pdb`,
`TSSK6_ATP_ref.sdf`); two are reconstructed, because neither is a file that
otherwise exists — the Vina pose lives inside a multi-model PDBQT ChimeraX
cannot read, and the Boltz pose is in its own prediction's frame rather than the
receptor's.
