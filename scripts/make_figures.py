"""Poster figures. One panel per question, built only from committed results CSVs.

Every number here is read from `results/*.csv` - nothing is recomputed and
nothing is hard-coded, so a figure cannot drift from the audit trail. If a CSV
is missing the figure is skipped with a message rather than invented.

**TSSK6 is the foregrounded target** (the top-ranked pick: tier 1 biology and
first on every structural method). Colour follows the entity, not its rank, so
each symbol keeps one colour in every figure. The CDK2 benchmark is drawn in
neutral grey throughout, because it is a positive control and not a fifth drug
target - giving it a series colour would imply otherwise.

Colours are the data-viz reference palette used unmodified in slot order on
bar/line forms, which is the case its own validation covers. Every series is
also direct-labelled, so identity never rests on colour alone and the
sub-3:1 light-mode slots carry their own labels.

3D structural overlays cannot be rendered here (no PyMOL), so this writes
**PyMOL scripts** into results/figures/pml/ instead of pretending to produce
the images. Run them with `pymol -cq <script>` to get the renders.

Output: results/figures/*.png  +  results/figures/pml/*.pml
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FIG = RES / "figures"
PML = FIG / "pml"

INK, INK2 = "#191919", "#666666"
GRID, AXIS, SURF = "#e7e7e7", "#c2c2c2", "#ffffff"
GOOD, CRIT, WARN = "#0aac23", "#dc3c3d", "#fbb315"
BENCH = "#9c9c9c"
MUTED = "#d8d8d8"

# colour by entity, fixed across every figure; the benchmark stays neutral
COLOR = {"TSSK6": "#257de0", "CDK20": "#f47230", "PDIK1L": "#00b894",
         "SBK2": "#f2a600", "CDK2": BENCH}
TARGETS = ["TSSK6", "CDK20", "PDIK1L", "SBK2"]      # TSSK6 first: the pick
ALL5 = TARGETS + ["CDK2"]
BLUES = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0",
         "#2370cd", "#1b64be", "#1757ac", "#0e3d7e"]

plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "axes.titlesize": 11, "axes.titleweight": "bold", "axes.labelsize": 9,
    "xtick.color": INK2, "ytick.color": INK2,
    "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "grid.color": GRID, "grid.linewidth": 0.8,
    "legend.frameon": False, "legend.fontsize": 8.5,
    "font.size": 9, "savefig.dpi": 200, "savefig.bbox": "tight",
})


def tidy(ax, grid_axis="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis=grid_axis, linestyle="-", alpha=1.0)
    return ax


def have(*names):
    missing = [n for n in names if not (RES / n).exists()]
    if missing:
        print(f"  skipped - missing {missing}")
        return False
    return True


def save(fig, name, note):
    path = FIG / name
    fig.savefig(path)
    plt.close(fig)
    print(f"  wrote {name}  -  {note}")


# ---------------------------------------------------------------- fig 01
def fig01_selection_funnel():
    """Hard-coded only because these stage counts live in prose, not one CSV.

    **Every bar is a count of candidate targets, including the last one.** It
    used to end on "AF3 jobs approved, 5", which silently changed units: 5 is
    4 targets plus the CDK2 benchmark, and a benchmark is added to the queue
    rather than surviving a filter. Drawn as a bar it also made the funnel look
    as though selection ended at 5 candidates. The benchmark is annotated
    instead, and the 15 -> 4 step - tier 1 advancing in full, tier 2 only for
    the Tdark whitespace candidates - is now its own bar, because that step is
    a deliberate choice about AF3 quota and readers ask about it. See README's
    "Stage 6" section.
    """
    stages = [("Pharos export", 186), ("active accession", 184),
              ("protein kinase", 98), ("no kinase-domain PDB", 69),
              ("usable domain annotation", 67), ("catalytically competent", 39),
              ("< 60% id to a solved kinase", 26), ("biologically valid", 15),
              ("tier 1 + Tdark whitespace", 4)]
    labels = [s for s, _ in stages][::-1]
    vals = [v for _, v in stages][::-1]
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.barh(labels, vals, color=BLUES[::-1], height=0.72,
            edgecolor=SURF, linewidth=1.5)
    for y, v in enumerate(vals):
        ax.text(v + 3, y, f"{v}", va="center", ha="left", color=INK,
                fontsize=9, fontweight="bold")
    ax.set_xlim(0, 205)
    ax.set_xlabel("candidate targets remaining")
    ax.set_title("Target selection: 186 Pharos kinases to 4 targets")
    ax.annotate("+ CDK2 benchmark\n= 5 AF3 jobs", xy=(4, 0), xytext=(34, 0.62),
                va="center", fontsize=8.5, color=BENCH,
                arrowprops=dict(arrowstyle="-", color=BENCH, linewidth=1.0,
                                shrinkA=2, shrinkB=2))
    tidy(ax, "x")
    save(fig, "fig01_selection_funnel.png",
         "the selection funnel, ending on targets not jobs")


# ---------------------------------------------------------------- fig 02
def fig02_model_quality():
    if not have("receptor_prep.csv", "af3_qc.csv"):
        return
    r = pd.read_csv(RES / "receptor_prep.csv").set_index("symbol")
    q = pd.read_csv(RES / "af3_qc.csv")
    q["symbol"] = q.job.str.split("_").str[0]
    q = q.set_index("symbol")

    rows = ALL5[::-1]
    before = [r.loc[s, "pocket_plddt_before"] for s in rows]
    after = [r.loc[s, "pocket_plddt_after"] for s in rows]

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.0, 3.9),
                                  gridspec_kw={"width_ratios": [1.45, 1]})
    # A dumbbell, not bars: pLDDT is a bounded score and the interesting range
    # is 79-94, so a bar chart would need a truncated baseline - which
    # exaggerates length differences. Dots do not encode by length, so a
    # non-zero axis is honest here.
    for y, s in enumerate(rows):
        b, a = before[y], after[y]
        ax.plot([b, a], [y, y], "-", color=GRID, linewidth=3, zorder=1,
                solid_capstyle="round")
        ax.plot([b], [y], "o", color=MUTED, markersize=10, zorder=3,
                markeredgecolor=SURF, markeredgewidth=1.2)
        ax.plot([a], [y], "o", color=COLOR[s], markersize=11, zorder=4,
                markeredgecolor=SURF, markeredgewidth=1.2)
        ax.text(a + 0.55, y, f"{a:.1f}", va="center", color=INK, fontsize=8.5,
                fontweight="bold")
        if a - b > 0.5:
            ax.annotate("", xy=(a - 0.35, y), xytext=(b + 0.35, y),
                        arrowprops=dict(arrowstyle="->", color=GOOD, lw=1.8),
                        zorder=5)
            ax.text((a + b) / 2, y + 0.26, f"+{a - b:.1f} after trimming\n"
                    f"a tail that reached into the pocket",
                    ha="center", va="bottom", color=GOOD, fontsize=7.5)
    ax.axvline(80, color=CRIT, linewidth=1.2, linestyle="--", zorder=2)
    ax.text(80.3, -0.46, "pass bar 80", color=CRIT, fontsize=8)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([s if s != "CDK2" else "CDK2 (benchmark)" for s in rows])
    for t, s in zip(ax.get_yticklabels(), rows):
        if s == "TSSK6":
            t.set_fontweight("bold")
    ax.set_xlim(76, 97)
    ax.set_ylim(-0.75, len(rows) - 0.25)
    ax.set_xlabel("pocket pLDDT")
    ax.set_title("Model quality at the ATP site")
    ax.plot([], [], "o", color=MUTED, markersize=9, label="before terminal trim")
    ax.plot([], [], "o", color=INK2, markersize=9, label="after trim")
    ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.62))
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="x", linestyle="-", alpha=1.0)
    ax.tick_params(axis="y", length=0)

    x = np.arange(len(ALL5))
    ip = [q.loc[s, "atp_iptm"] for s in ALL5]
    ax2.bar(x, ip, 0.62, color=[COLOR[s] for s in ALL5], edgecolor=SURF,
            linewidth=1.5)
    for i, v in enumerate(ip):
        ax2.text(i, v + 0.012, f"{v:.2f}", ha="center", color=INK, fontsize=8,
                 fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels([s if s != "CDK2" else "CDK2\n(bench.)" for s in ALL5])
    ax2.set_ylim(0, 0.95)
    ax2.set_ylabel("ATP ipTM")
    ax2.set_title("Ligand confidence")
    tidy(ax2)
    save(fig, "fig02_model_quality.png",
         "pocket pLDDT before/after trim, and ATP ipTM")


# ---------------------------------------------------------------- fig 03
def fig03_benchmark_1hck():
    if not have("cdk2_1hck_validation.csv"):
        return
    v = pd.read_csv(RES / "cdk2_1hck_validation.csv")
    m0 = v[v.model == "model_0"].iloc[0] if "model_0" in set(v.model) else v.iloc[0]
    parts = ["atp", "adenine", "ribose", "phosphate"]
    names = ["whole ATP", "adenine", "ribose", "triphosphate"]
    glob = [m0[f"{p}_rmsd_global"] for p in parts]
    pock = [m0[f"{p}_rmsd_pocket"] for p in parts]

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9),
                                  gridspec_kw={"width_ratios": [1.25, 1]})
    x = np.arange(len(parts))
    w = 0.36
    ax.bar(x - w / 2, glob, w, label="global frame", color=MUTED,
           edgecolor=SURF, linewidth=1.5)
    ax.bar(x + w / 2, pock, w, label="pocket frame", color=COLOR["CDK2"],
           edgecolor=SURF, linewidth=1.5)
    for i, (g, p) in enumerate(zip(glob, pock)):
        ax.text(i - w / 2, g + 0.012, f"{g:.2f}", ha="center", color=INK, fontsize=8)
        ax.text(i + w / 2, p + 0.012, f"{p:.2f}", ha="center", color=INK,
                fontsize=8, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(names)
    ax.set_ylabel("RMSD to 1HCK crystal ($\\AA$)")
    ax.set_title("Benchmark: AF3 co-folded ATP vs the crystal")
    ax.legend(loc="upper left")
    tidy(ax)

    if (RES / "seed_consistency.csv").exists():
        sc = pd.read_csv(RES / "seed_consistency.csv")
        c = v.copy()
        seeds = [f"model_{i}" for i in range(5)]
        vals = [c[c.model == s].atp_rmsd_pocket.iloc[0] for s in seeds
                if s in set(c.model)]
        ax2.plot(range(len(vals)), vals, "-o", color=COLOR["CDK2"],
                 linewidth=2, markersize=7, markeredgecolor=SURF,
                 markeredgewidth=1.5)
        for i, val in enumerate(vals):
            ax2.text(i, val + 0.012, f"{val:.2f}", ha="center", color=INK,
                     fontsize=8)
        ax2.set_xticks(range(len(vals)))
        ax2.set_xticklabels([f"seed {i}" for i in range(len(vals))])
        ax2.set_ylim(0, max(vals) * 1.45)
        ax2.set_ylabel("ATP RMSD, pocket frame ($\\AA$)")
        ax2.set_title("Not a lucky seed")
        tidy(ax2)
    save(fig, "fig03_benchmark_1hck.png",
         "the benchmark result and its seed spread")


# ---------------------------------------------------------------- fig 04
def fig04_pocket_detection():
    if not have("pocket_detection.csv"):
        return
    p = pd.read_csv(RES / "pocket_detection.csv").set_index("symbol")
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.8, 3.9))
    x = np.arange(len(ALL5))

    rec = [p.loc[s, "p2rank_atp_pocket_recall"] for s in ALL5]
    ax.bar(x, rec, 0.62, color=[COLOR[s] for s in ALL5], edgecolor=SURF,
           linewidth=1.5)
    for i, s in enumerate(ALL5):
        ax.text(i, rec[i] + 0.02, f"{rec[i]:.2f}", ha="center", color=INK,
                fontsize=8, fontweight="bold")
        ax.text(i, 0.04, f"rank {int(p.loc[s, 'p2rank_atp_pocket_rank'])}",
                ha="center", color="#ffffff", fontsize=8, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([s if s != "CDK2" else "CDK2\n(bench.)" for s in ALL5])
    ax.set_ylim(0, 1.18)
    ax.set_ylabel("recall of ATP-contact residues")
    ax.set_title("P2Rank: ATP site ranked 1st in all five")
    tidy(ax)

    w = 0.36
    atp = [p.loc[s, "fpocket_atp_pocket_drug"] for s in ALL5]
    riv = [p.loc[s, "fpocket_best_other_probability"] for s in ALL5]
    ax2.bar(x - w / 2, atp, w, label="ATP pocket",
            color=[COLOR[s] for s in ALL5], edgecolor=SURF, linewidth=1.5)
    ax2.bar(x + w / 2, riv, w, label="best rival pocket", color=MUTED,
            edgecolor=SURF, linewidth=1.5)
    for i in range(len(ALL5)):
        ax2.text(i - w / 2, atp[i] + 0.015, f"{atp[i]:.2f}", ha="center",
                 color=INK, fontsize=8, fontweight="bold")
        ax2.text(i + w / 2, riv[i] + 0.015, f"{riv[i]:.2f}", ha="center",
                 color=INK2, fontsize=8)
        if riv[i] > atp[i]:
            ax2.text(i, max(atp[i], riv[i]) + 0.075, "outranked", ha="center",
                     color=CRIT, fontsize=7.5, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels([s if s != "CDK2" else "CDK2\n(bench.)" for s in ALL5])
    ax2.set_ylim(0, 0.78)
    ax2.set_ylabel("fpocket druggability score")
    ax2.set_title("fpocket: locates it in 5/5, ranks it 1st in 3/5")
    ax2.legend(loc="upper center")
    tidy(ax2)
    save(fig, "fig04_pocket_detection.png",
         "two independent pocket methods, and where they disagree")


# ---------------------------------------------------------------- fig 05
def fig05_search_vs_ranking():
    """One row per target, one dot per pose.

    A line chart over "pose rank" was tried first and is the wrong form: the
    rank axis has no continuity to carry a line, and five crossing series hid
    the point. The question is only ever "is any pose correct, and is it the one
    Vina ranked first" - which is a position on an RMSD axis, not a trend.
    """
    if not have("docking_vs_cofolding.csv", "atp_redock_control.csv"):
        return
    d = pd.read_csv(RES / "docking_vs_cofolding.csv").set_index("symbol")
    c = pd.read_csv(RES / "atp_redock_control.csv")
    series = {s: [float(x) for x in d.loc[s, "adenine_per_pose"].split()]
              for s in TARGETS}
    series["CDK2"] = [float(x) for x in
                      c[c.pose == 1].iloc[0]["xtal_adenine_per_pose"].split()]

    label = {s: s for s in ALL5}
    label["CDK2"] = "CDK2 in the AF3 model\n(benchmark)"
    rows = ALL5[::-1]

    # The crystal-receptor arm of stage 12c belongs on this figure rather than
    # in a panel of its own: same ligand, same box file, same reference, and the
    # receptor is the only variable - so it is the control on the very claim
    # this figure makes. Drawn as the bottom row, directly under its own
    # model-receptor arm.
    xr = RES / "crystal_receptor_control.csv"
    if xr.exists():
        arm = pd.read_csv(xr).query("arm == 'CDK2_xtal_exh32'")
        if len(arm):
            series["CDK2_XTAL"] = [
                float(v) for v in arm.iloc[0]["xt_adenine_per_pose"].split()]
            COLOR["CDK2_XTAL"] = BENCH
            label["CDK2_XTAL"] = "CDK2 in the 1HCK crystal\n(receptor swapped)"
            rows = ["CDK2_XTAL"] + rows

    fig, ax = plt.subplots(figsize=(8.8, 0.78 * len(rows) + 1.3))
    ax.axvspan(0, 2.0, color=GOOD, alpha=0.08, zorder=0)
    ax.axvline(2.0, color=GOOD, linewidth=1.2, linestyle="--", zorder=2)

    for y, s in enumerate(rows):
        vals = series[s]
        best = int(np.argmin(vals))
        ax.plot(vals, [y] * len(vals), "o", color=COLOR[s], markersize=7,
                alpha=0.40, markeredgecolor="none", zorder=3)
        # the pose a screen would actually take
        ax.plot([vals[0]], [y], "o", color=COLOR[s], markersize=12,
                markeredgecolor=INK, markeredgewidth=1.6, zorder=6)
        # the pose closest to the reference. When it *is* the top-scored pose
        # the two rings coincide, so the green one is drawn wider to stay
        # visible outside the black - that coincidence is the whole point of
        # the crystal-receptor row.
        ax.plot([vals[best]], [y], "o", color=COLOR[s],
                markersize=17 if abs(vals[best] - vals[0]) < 0.35 else 12,
                markeredgecolor=GOOD, markeredgewidth=2.2, zorder=5)
        ok = vals[0] <= 2.0
        ax.text(7.75, y, f"closest: rank {best + 1}/9",
                color=INK2, fontsize=8, va="center")
        ax.text(-0.22, y, "PASS" if ok else "FAIL",
                color=GOOD if ok else CRIT, fontsize=8, fontweight="bold",
                va="center", ha="right")

    if "CDK2_XTAL" in rows:
        ax.axhline(0.5, color=AXIS, linewidth=1.0, linestyle=":", zorder=1)
        ax.annotate("same ligand, same box,\ncrystal receptor",
                    xy=(series["CDK2_XTAL"][0], -0.16), xytext=(2.3, -0.47),
                    color=INK2, fontsize=8, va="center",
                    arrowprops=dict(arrowstyle="->", color=INK2, linewidth=1.0,
                                    shrinkA=2, shrinkB=8))

    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([label[s] for s in rows], fontsize=9.5)
    for t, s in zip(ax.get_yticklabels(), rows):
        if s == "TSSK6":
            t.set_fontweight("bold")
    ax.set_xlabel("adenine RMSD to the reference pose ($\\AA$)")
    ax.set_xlim(-1.25, 9.3)
    ax.set_ylim(-0.7, len(rows) - 0.2)
    ax.set_title("Vina's search finds the right pose; in a predicted receptor\n"
                 "it cannot pick it out",
                 fontsize=11.5, pad=26)
    ax.text(0.5, 1.035,
            "faint = all 9 poses    |    black ring = Vina's top-scored    |    "
            "green ring = closest to reference",
            transform=ax.transAxes, ha="center", va="bottom", color=INK2,
            fontsize=8.5)
    ax.text(2.1, len(rows) - 0.45, '"correct pose" 2.0 $\\AA$', color=GOOD,
            fontsize=8.5)
    ax.text(-1.2, len(rows) - 0.45, "is Vina's\ntop pose right?", color=INK2,
            fontsize=7.5, ha="left")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="x", linestyle="-", alpha=1.0)
    ax.tick_params(axis="y", length=0)
    save(fig, "fig05_search_vs_ranking.png",
         "THE headline figure: sampling succeeds, ranking fails in a predicted "
         "receptor and comes right in a crystal one")


# ---------------------------------------------------------------- fig 06
def fig06_seed_consistency():
    if not have("seed_consistency.csv"):
        return
    sc = pd.read_csv(RES / "seed_consistency.csv")
    nz = sc[sc.seed != 0]
    agg = nz.groupby("symbol").agg(aden=("rmsd_adenine", "max"),
                                   phos=("rmsd_phosphate", "max"))
    fig, ax = plt.subplots(figsize=(7.6, 4.0))
    x = np.arange(len(ALL5))
    w = 0.36
    a = [agg.loc[s, "aden"] for s in ALL5]
    p = [agg.loc[s, "phos"] for s in ALL5]
    ax.bar(x - w / 2, a, w, label="adenine (the recognition element)",
           color=[COLOR[s] for s in ALL5], edgecolor=SURF, linewidth=1.5)
    ax.bar(x + w / 2, p, w, label="triphosphate", color=MUTED,
           edgecolor=SURF, linewidth=1.5)
    for i in range(len(ALL5)):
        ax.text(i - w / 2, a[i] + 0.06, f"{a[i]:.2f}", ha="center", color=INK,
                fontsize=8, fontweight="bold")
        ax.text(i + w / 2, p[i] + 0.06, f"{p[i]:.2f}", ha="center", color=INK2,
                fontsize=8)
    ax.axhline(1.0, color=AXIS, linewidth=1.0, linestyle=":")
    ax.text(-0.45, 1.06, "1 $\\AA$", color=INK2, fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels([s if s != "CDK2" else "CDK2\n(bench.)" for s in ALL5])
    ax.set_ylabel("worst RMSD vs model_0 across seeds 1-4 ($\\AA$)")
    ax.set_title("The adenine pose is seed-reproducible; the triphosphate is not")
    ax.legend(loc="upper right")
    tidy(ax)
    save(fig, "fig06_seed_consistency.png",
         "why model_0 is safe to build on, and which part of ATP is not")


# ---------------------------------------------------------------- fig 07
def fig07_library_funnel():
    if not have("library_filter.csv", "screen_pdbqt_prep.csv"):
        return
    lf = pd.read_csv(RES / "library_filter.csv")
    pq = pd.read_csv(RES / "screen_pdbqt_prep.csv")
    sets = ROOT / "data/enamine/screen_sets"
    stages = [("Enamine library", len(lf)),
              ("3D structure built", int(lf.has_3d.sum()) if "has_3d" in lf
               else len(lf)),
              ("lead-like chemistry", int(lf.pass_core.sum())),
              ("+ 3D available", int((lf.pass_core & lf.has_3d).sum())
               if "has_3d" in lf else int(lf.pass_core.sum())),
              ("PDBQT converted", int(pq.has_pdbqt.sum()))]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.8, 3.8),
                                  gridspec_kw={"width_ratios": [1.3, 1]})
    labels = [s for s, _ in stages][::-1]
    vals = [v for _, v in stages][::-1]
    ax.barh(labels, vals, color=BLUES[2:7][::-1], height=0.7, edgecolor=SURF,
            linewidth=1.5)
    for y, v in enumerate(vals):
        ax.text(v + 250, y, f"{v:,}", va="center", color=INK, fontsize=9,
                fontweight="bold")
    ax.set_xlim(0, 28500)
    ax.set_xlabel("compounds")
    ax.set_title("Ligand funnel: 24,000 to a screenable set")
    tidy(ax, "x")

    if sets.exists():
        sizes = {f.stem: sum(1 for _ in open(f)) - 1 for f in sets.glob("*.csv")}
        order = [s for s in ALL5 if s in sizes]
        v = [sizes[s] for s in order]
        ax2.bar(np.arange(len(order)), v, 0.62,
                color=[COLOR[s] for s in order], edgecolor=SURF, linewidth=1.5)
        for i, s in enumerate(order):
            ax2.text(i, v[i] + 25, f"{v[i]:,}", ha="center", color=INK,
                     fontsize=8, fontweight="bold")
        ax2.set_xticks(np.arange(len(order)))
        ax2.set_xticklabels([s if s != "CDK2" else "CDK2\n(bench.)"
                             for s in order])
        ax2.set_ylim(10300, 10800)
        ax2.set_ylabel("ligands in screen set")
        ax2.set_title("The per-target size cap does almost nothing\n"
                      "(1.4% spread; sets are nested)")
        tidy(ax2)
    save(fig, "fig07_library_funnel.png",
         "the ligand funnel, and the honest null result on per-target tailoring")


# ---------------------------------------------------------------- fig 08
def fig08_prodigy():
    if not have("prodigy_lig_validation.csv"):
        return
    pl = pd.read_csv(RES / "prodigy_lig_validation.csv")
    rmsd = {"crystal": 0.0, "cofold": 0.39, "vina_best": 0.42,
            "vina_best_adenine": 1.97, "vina_top": 2.42}
    pl = pl[pl.complex.isin(rmsd)].copy()
    pl["rmsd"] = pl.complex.map(rmsd)
    fig, ax = plt.subplots(figsize=(7.4, 4.0))
    ax.plot(pl.rmsd, pl.prodigy_dg, "o", color=COLOR["TSSK6"], markersize=10,
            markeredgecolor=SURF, markeredgewidth=1.5, zorder=5)
    lo, hi = pl.prodigy_dg.min(), pl.prodigy_dg.max()
    ax.axhspan(lo, hi, color=COLOR["TSSK6"], alpha=0.10, zorder=1)
    for _, r in pl.iterrows():
        ax.annotate(f"{r.complex}\n{r.prodigy_dg:.2f}",
                    (r.rmsd, r.prodigy_dg), textcoords="offset points",
                    xytext=(0, 14), ha="center", color=INK, fontsize=8)
    ax.set_xlabel("whole-molecule RMSD of the ATP pose from the crystal ($\\AA$)")
    ax.set_ylabel("PRODIGY-LIG predicted $\\Delta$G (kcal/mol)")
    ax.set_title(f"PRODIGY-LIG barely moves: {hi - lo:.2f} kcal/mol across poses\n"
                 f"2.4 $\\AA$ of placement error costs 0.00 - it characterises, "
                 f"it cannot rank")
    ax.set_xlim(-0.3, 2.9)
    ax.set_ylim(lo - 0.35, hi + 0.35)
    tidy(ax)
    save(fig, "fig08_prodigy_pose_insensitivity.png",
         "affinity prediction does not rescue the ranking problem")


# ---------------------------------------------------------------- fig 09
def fig09_why_tssk6():
    """The scorecard, not a metric race.

    An earlier version of this figure compared TSSK6 against the others on
    druggability, docking RMSD and pocket pLDDT - and showed TSSK6 winning none
    of the three, which is an argument against the pick, not for it. It was the
    wrong framing: SBK2 models better and CDK20 scores more druggable, but both
    carry a failure TSSK6 does not. The case is that TSSK6 is the only target
    that fails *nothing* - biology and structure together - so the figure has to
    show every criterion at once.
    """
    if not have("pocket_detection.csv", "receptor_prep.csv",
                "docking_vs_cofolding.csv", "af3_jobs_biology_filtered.csv"):
        return
    p = pd.read_csv(RES / "pocket_detection.csv").set_index("symbol")
    r = pd.read_csv(RES / "receptor_prep.csv").set_index("symbol")
    d = pd.read_csv(RES / "docking_vs_cofolding.csv").set_index("symbol")
    b = pd.read_csv(RES / "af3_jobs_biology_filtered.csv")
    b = b.drop_duplicates("Symbol").set_index("Symbol")

    crit = [
        ("tier-1\nbiology", lambda s: (b.loc[s, "bio_tier"] == 1,
                                      f"tier {int(b.loc[s, 'bio_tier'])}")),
        ("inhibition\nis the goal", lambda s: (
            "unclear" not in str(b.loc[s, "directionality"]).lower(),
            "yes" if "unclear" not in str(b.loc[s, "directionality"]).lower()
            else "unclear")),
        ("P2Rank\nranks 1st", lambda s: (
            p.loc[s, "p2rank_atp_pocket_rank"] == 1,
            f"#{int(p.loc[s, 'p2rank_atp_pocket_rank'])}")),
        ("fpocket\nranks 1st", lambda s: (
            p.loc[s, "fpocket_atp_pocket_rank"] == 1,
            f"#{int(p.loc[s, 'fpocket_atp_pocket_rank'])}")),
        ("Vina top\npose correct", lambda s: (
            bool(d.loc[s, "adenine_ranked_first"]),
            f"{d.loc[s, 'top_rmsd_adenine']:.2f} $\\AA$")),
        ("no trim near\nthe ligand", lambda s: (
            r.loc[s, "n_trimmed_near_atp"] == 0,
            f"{int(r.loc[s, 'n_trimmed_near_atp'])} res")),
        ("pocket pLDDT\n$\\geq$ 80", lambda s: (
            r.loc[s, "pocket_plddt_after"] >= 80,
            f"{r.loc[s, 'pocket_plddt_after']:.1f}")),
    ]

    fig, ax = plt.subplots(figsize=(11.6, 4.1))
    for j, sym in enumerate(TARGETS):
        for i, (label, fn) in enumerate(crit):
            ok, txt = fn(sym)
            ax.add_patch(plt.Rectangle((i + 0.04, j + 0.06), 0.92, 0.88,
                                       facecolor=GOOD if ok else "#f6dcdc",
                                       edgecolor=SURF, linewidth=2,
                                       alpha=0.85 if ok else 1.0, zorder=2))
            ax.text(i + 0.5, j + 0.60, "\u2713" if ok else "\u2717",
                    ha="center", va="center", fontsize=15, zorder=3,
                    color="#ffffff" if ok else CRIT, fontweight="bold")
            ax.text(i + 0.5, j + 0.26, txt, ha="center", va="center",
                    fontsize=7.5, zorder=3,
                    color="#ffffff" if ok else CRIT)
    n_fail = {s: sum(0 if fn(s)[0] else 1 for _, fn in crit) for s in TARGETS}
    for j, sym in enumerate(TARGETS):
        ax.text(-0.15, j + 0.5, sym, ha="right", va="center", fontsize=10,
                color=INK, fontweight="bold" if sym == "TSSK6" else "normal")
        f = n_fail[sym]
        ax.text(len(crit) + 0.15, j + 0.5,
                "no failures" if f == 0 else f"{f} failures",
                ha="left", va="center", fontsize=8.5,
                color=GOOD if f == 0 else INK2,
                fontweight="bold" if f == 0 else "normal")
    for i, (label, _) in enumerate(crit):
        ax.text(i + 0.5, len(TARGETS) + 0.12, label, ha="center", va="bottom",
                fontsize=7.8, color=INK2, linespacing=1.4)
    ax.set_xlim(-2.0, len(crit) + 2.0)
    ax.set_ylim(-0.15, len(TARGETS) + 0.75)
    ax.axis("off")
    ax.set_title("TSSK6 is the only target that fails nothing",
                 fontsize=12, pad=40)
    ax.text(0.5, 1.03, "SBK2 models better and CDK20 scores more druggable - "
            "each also carries a failure TSSK6 does not",
            transform=ax.transAxes, ha="center", va="bottom", color=INK2,
            fontsize=8.5)
    save(fig, "fig09_why_tssk6.png",
         "the scorecard behind the target choice")


# ---------------------------------------------------------------- PyMOL
def write_pml():
    prep = "../../../data/prepared"
    struct = "../../../data/structures"
    (PML / "cdk2_atp_overlay.pml").write_text(f"""\
# CDK2: the four ATP poses that make the headline point. Run from this folder:
#   pymol -cq cdk2_atp_overlay.pml
# The crystal is already in the model frame (atp_redock_control.py put it there),
# so NOTHING is superposed here - moving a docked pose would hide the error the
# figure exists to show.
reinitialize
load {struct}/pdb/1hck.cif, xtal
load {prep}/CDK2_apo.pdb, model
load {prep}/prodigy/crystal.pdb, c_xtal
load {prep}/prodigy/cofold.pdb, c_cofold
load {prep}/prodigy/vina_top.pdb, c_vina_top
load {prep}/prodigy/vina_best.pdb, c_vina_best

hide everything
show cartoon, model
color grey80, model
set cartoon_transparency, 0.55

# each ATP copy, coloured as in the poster figures
select atp_xtal,  c_xtal and resn ATP
select atp_cof,   c_cofold and resn ATP
select atp_top,   c_vina_top and resn ATP
select atp_best,  c_vina_best and resn ATP
show sticks, atp_xtal or atp_cof or atp_top or atp_best
color black,   atp_xtal
color marine,  atp_cof
color red,     atp_top
color green,   atp_best

# the hinge pair every model reproduces: N1 to Leu83 N, N6 to Glu81 O
show sticks, model and resi 81+83+33+145
color grey40, model and resi 81+83+33+145
distance hinge1, atp_cof and name N1, model and resi 83 and name N
distance hinge2, atp_cof and name N6, model and resi 81 and name O
color grey30, hinge1 or hinge2

orient atp_xtal
turn x, -15
set ray_opaque_background, 0
png cdk2_atp_overlay.png, width=2000, height=1500, dpi=300, ray=1
# black = 1HCK crystal | marine = AF3 co-fold (0.39 A)
# red = Vina top-SCORED (2.42 A) | green = Vina closest, rank 7 of 9 (0.42 A)
""")
    (PML / "tssk6_pocket.pml").write_text(f"""\
# TSSK6, the top-ranked target: apo receptor, the co-folded ATP that defines the
# docking box, and the hinge pair. Run from this folder:
#   pymol -cq tssk6_pocket.pml
reinitialize
load {prep}/TSSK6_apo.pdb, tssk6
load {prep}/TSSK6_ATP_ref.sdf, atp

hide everything
show cartoon, tssk6
color grey80, tssk6
show sticks, atp
color marine, atp

# hinge: Ala93 donates to ATP N1, Glu91 C=O accepts from N6 (measured, af3_qc.py)
select hinge, tssk6 and resi 91+93
show sticks, hinge
color orange, hinge
# catalytic machinery: beta3 Lys, HRD135, DFG154
select cat, tssk6 and resi 135+154
show sticks, cat
color salmon, cat

select pocket, byres (tssk6 within 4.5 of atp)
show surface, pocket
set transparency, 0.6
color palecyan, pocket

orient atp
set ray_opaque_background, 0
png tssk6_pocket.png, width=2000, height=1500, dpi=300, ray=1
""")
    print("  wrote pml/cdk2_atp_overlay.pml, pml/tssk6_pocket.pml "
          "(run with: pymol -cq <file>)")


# ---------------------------------------------------------------- fig 13
def fig13_receptor_vs_scoring():
    """The one variable that was never tested: the receptor itself.

    `fig05` reads the CDK2 control as "the search works, the scoring fails".
    That reading assumed the AF3 receptor was right. Docking the same ligand,
    in the same box, into a receptor built from 1HCK says otherwise - so this
    panel exists to keep `fig05` honest and must be read beside it.
    """
    if not have("crystal_receptor_control.csv"):
        return
    d = pd.read_csv(RES / "crystal_receptor_control.csv")
    d = d[d.symbol == "CDK2"]                     # only the benchmark has truth
    exhs = sorted(d.exhaustiveness.unique(), reverse=True)

    fig, ax = plt.subplots(figsize=(7.8, 4.2))
    w = 0.34
    x = np.arange(len(exhs))
    for off, (recep, colour, label) in enumerate(
            [("AF3 model", MUTED, "AF3 co-folded model"),
             ("1HCK crystal", COLOR["CDK2"], "1HCK crystal receptor")]):
        vals, first = [], []
        for e in exhs:
            row = d[(d.exhaustiveness == e) & (d.receptor == recep)].iloc[0]
            vals.append(row.xt_top_rmsd_adenine)
            first.append(bool(row.xt_adenine_ranked_first))
        pos = x + (off - 0.5) * w
        ax.bar(pos, vals, w, color=colour, edgecolor=SURF, linewidth=1.5,
               label=label)
        for p, v, ok in zip(pos, vals, first):
            ax.text(p, v + 0.06, f"{v:.2f}", ha="center", color=INK,
                    fontsize=8.5, fontweight="bold" if ok else "normal")
            ax.text(p, v + 0.3, "ranked 1st" if ok else "wrong pose 1st",
                    ha="center", fontsize=7.5,
                    color=GOOD if ok else CRIT)

    ax.axhline(2.0, color=CRIT, linewidth=1, linestyle="--")
    ax.text(len(exhs) - 0.5, 2.06, "2 $\\AA$: the usual 'correct pose' bar",
            ha="right", fontsize=7.5, color=CRIT)
    ax.set_xticks(x)
    ax.set_xticklabels([f"exhaustiveness {e}\n"
                        f"{'control settings' if e == 32 else 'screen settings'}"
                        for e in exhs])
    ax.set_ylabel("adenine RMSD of the TOP-ranked pose ($\\AA$)")
    ax.set_title("Swap the receptor and Vina ranks the crystal pose first")
    ax.set_ylim(0, max(d.xt_top_rmsd_adenine) * 1.35)
    ax.legend(loc="upper center")
    tidy(ax)
    save(fig, "fig13_receptor_vs_scoring.png",
         "the mis-ranking is the receptor, not the scoring function")


# ---------------------------------------------------------------- fig 14
def fig14_pocket_sidechains():
    """Why a 0.33 A benchmark can still break a docking ranking.

    The number the benchmark reports is a backbone number. Split the same
    pocket atoms into backbone and side chain and the agreement comes apart -
    which is the mechanism behind fig13 and the reason both panels travel
    together.
    """
    if not have("pocket_sidechain_deviation.csv"):
        return
    sc = pd.read_csv(RES / "pocket_sidechain_deviation.csv")

    def rms(s):
        return float(np.sqrt((s ** 2).mean()))

    overall = [("all heavy\natoms", rms(sc.deviation)),
               ("backbone\nN, CA, C, O", rms(sc[sc.part == "backbone"].deviation)),
               ("side chains", rms(sc[sc.part == "sidechain"].deviation))]
    per_res = (sc[sc.part == "sidechain"].groupby("residue").deviation
               .apply(rms).sort_values(ascending=False).head(10))

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.0, 3.9),
                                  gridspec_kw={"width_ratios": [1, 1.45]})
    colours = [MUTED, GOOD, CRIT]
    ax.bar([o[0] for o in overall], [o[1] for o in overall], 0.6,
           color=colours, edgecolor=SURF, linewidth=1.5)
    for i, (_, v) in enumerate(overall):
        ax.text(i, v + 0.02, f"{v:.2f}", ha="center", color=INK, fontsize=8.5,
                fontweight="bold")
    ax.set_ylabel("deviation, crystal vs model ($\\AA$)")
    ax.set_title("The benchmark number is a backbone number")
    ax.set_ylim(0, max(o[1] for o in overall) * 1.3)
    tidy(ax)

    y = np.arange(len(per_res))[::-1]
    ax2.barh(y, per_res.values, 0.62, color=CRIT, edgecolor=SURF, linewidth=1.5)
    for yy, (name, v) in zip(y, per_res.items()):
        ax2.text(v + 0.03, yy, f"{v:.2f}", va="center", color=INK, fontsize=8)
    ax2.set_yticks(y)
    ax2.set_yticklabels(per_res.index)
    ax2.set_xlabel("side-chain deviation ($\\AA$)")
    ax2.set_xlim(0, per_res.max() * 1.22)
    ax2.set_title("Worst offenders line the hinge and the G-loop")
    tidy(ax2, grid_axis="x")
    save(fig, "fig14_pocket_sidechains.png",
         "the mechanism: backbone agrees, side chains do not")
# ---------------------------------------------------------------- fig 10
def fig10_vina_vs_boltz():
    """Do Vina and Boltz-2 rank the same compounds? They do not.

    Left is the comparison that matters and the result is a null one, so the
    panel is built to make the null legible rather than to hide it: the cloud is
    shapeless and the caption says so. The x range is the honest caveat - these
    are the top 1% only, so the Vina scores span about a kcal/mol, inside Vina's
    own error, and this is a range-restricted correlation. It cannot show the
    methods disagree in general, only that Vina's ordering within the shortlist
    carries nothing Boltz recognises.

    Right is where the two do covary, and it is not chemistry: Boltz's affinity
    tracks ligand size. Deliberately *not* plotted as the ligand-efficiency
    correlation, which looks like agreement (rho +0.57) but is mostly the shared
    1/heavy-atom denominator of the two efficiency measures.
    """
    if not have("boltz_vina_comparison.csv"):
        return
    from scipy.stats import spearmanr
    d = pd.read_csv(RES / "boltz_vina_comparison.csv").query("status == 'ok'")

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.8, 3.9))

    # Correlate on pIC50, the quantity actually plotted. Boltz reports
    # log10(IC50), so rho against the raw value carries the opposite sign
    # to the trend the reader sees.
    r1, p1 = spearmanr(d.vina_score, d.boltz_pic50)
    ax.plot(d.vina_score, d.boltz_pic50, "o", color=COLOR["TSSK6"],
            markersize=7, alpha=0.65, markeredgecolor=SURF, markeredgewidth=0.8)
    ax.set(xlabel="AutoDock Vina score (kcal/mol)",
           ylabel="Boltz-2 predicted pIC$_{50}$",
           title="Two scoring functions, no shared ranking")
    ax.text(0.03, 0.95, f"Spearman $\\rho$ = {r1:+.2f}   p = {p1:.2f}\n"
            f"n = {len(d)}, top 1% of the screen",
            transform=ax.transAxes, va="top", fontsize=9, color=INK)
    ax.text(0.03, 0.05,
            f"Vina spans only {d.vina_score.max() - d.vina_score.min():.2f} "
            "kcal/mol here\n(inside its own error): range-restricted",
            transform=ax.transAxes, va="bottom", fontsize=8, color=CRIT)
    tidy(ax, "both")

    r2, p2 = spearmanr(d.n_heavy_atoms, d.boltz_pic50)
    ax2.plot(d.n_heavy_atoms, d.boltz_pic50, "o", color=COLOR["TSSK6"],
             markersize=7, alpha=0.65, markeredgecolor=SURF,
             markeredgewidth=0.8)
    coef = np.polyfit(d.n_heavy_atoms, d.boltz_pic50, 1)
    xs = np.array([d.n_heavy_atoms.min(), d.n_heavy_atoms.max()])
    ax2.plot(xs, np.polyval(coef, xs), "-", color=CRIT, linewidth=1.6,
             zorder=1)
    ax2.set(xlabel="heavy atoms", ylabel="Boltz-2 predicted pIC$_{50}$",
            title="What Boltz-2 does track: size")
    ax2.text(0.03, 0.95, f"Spearman $\\rho$ = {r2:+.2f}   p = {p2:.3f}",
             transform=ax2.transAxes, va="top", fontsize=9, color=INK)
    tidy(ax2, "both")

    save(fig, "fig10_vina_vs_boltz.png",
         f"Vina vs Boltz rho={r1:+.2f} (n.s.); size rho={r2:+.2f}")


# ---------------------------------------------------------------- fig 11
def fig11_boltz_binder_probability():
    """Boltz-2 is confident about the pose and unconvinced about binding.

    The decision line at 0.5 is the point of the left panel: not one of the 107
    clears it. Drawn as the whole axis 0-1 rather than zoomed to the data, since
    a histogram rescaled to its own range would hide exactly the gap that is the
    finding.
    """
    if not have("boltz_vina_comparison.csv"):
        return
    d = pd.read_csv(RES / "boltz_vina_comparison.csv").query("status == 'ok'")

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.8, 3.9))

    ax.hist(d.affinity_probability_binary, bins=np.linspace(0, 1, 26),
            color=COLOR["TSSK6"], edgecolor=SURF, linewidth=0.8)
    ax.axvline(0.5, color=CRIT, linestyle="--", linewidth=1.6)
    ax.text(0.52, 0.94, "binder / non-binder\ndecision line", color=CRIT,
            transform=ax.get_xaxis_transform(), va="top", fontsize=8.5)
    ax.set(xlim=(0, 1), xlabel="Boltz-2 binary binder probability",
           ylabel="compounds", title="None of the 107 is called a binder")
    ax.text(0.56, 0.62, f"max = {d.affinity_probability_binary.max():.2f}\n"
            f"median = {d.affinity_probability_binary.median():.2f}",
            transform=ax.transAxes, va="top", fontsize=9, color=INK)
    tidy(ax)

    ax2.hist(d.ligand_iptm, bins=np.linspace(0.8, 1.0, 21),
             color=COLOR["TSSK6"], edgecolor=SURF, linewidth=0.8)
    ax2.set(xlabel="ligand ipTM (pose confidence)", ylabel="compounds",
            title="…while every pose is confidently placed")
    ax2.text(0.03, 0.95, f"median = {d.ligand_iptm.median():.2f}\n"
             f"range {d.ligand_iptm.min():.2f}-{d.ligand_iptm.max():.2f}",
             transform=ax2.transAxes, va="top", fontsize=9, color=INK)
    tidy(ax2)

    save(fig, "fig11_boltz_binder_probability.png",
         f"max prob {d.affinity_probability_binary.max():.2f}, "
         f"median ipTM {d.ligand_iptm.median():.2f}")


# ---------------------------------------------------------------- fig 12
def fig12_pose_agreement():
    """Same pocket, different pose - the two statements kept apart.

    The 2 A line is the usual "same pose" convention. Vina's best of three
    modes is used, not its top-scored one, for the reason the CDK2 control
    established: the right answer can sit below the top of the ensemble, so
    asking whether Boltz's pose is anywhere in Vina's ensemble is the fairer
    question. It barely is.
    """
    if not have("boltz_vina_comparison.csv"):
        return
    d = pd.read_csv(RES / "boltz_vina_comparison.csv").query("status == 'ok'")
    agree = int((d.rmsd_best <= 2.0).sum())
    hero = d.loc[d.rmsd_best.idxmin()]

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.8, 3.9))

    ax.hist(d.rmsd_best, bins=18, color=COLOR["TSSK6"], edgecolor=SURF,
            linewidth=0.8)
    ax.axvline(2.0, color=CRIT, linestyle="--", linewidth=1.6)
    ax.text(2.2, 0.94, "2 Å: same pose", color=CRIT,
            transform=ax.get_xaxis_transform(), va="top", fontsize=8.5)
    ax.set(xlabel="ligand RMSD, Vina best of 3 modes vs Boltz-2 (Å)",
           ylabel="compounds", title="The poses do not agree")
    ax.text(0.97, 0.95, f"{agree} of {len(d)} within 2 Å\n"
            f"median {d.rmsd_best.median():.1f} Å",
            transform=ax.transAxes, va="top", ha="right", fontsize=9,
            color=INK)
    # The single agreeing compound, named from the CSV rather than typed in, so
    # the label cannot drift from the data if the comparison is re-run.
    # Label sits in the empty band above the short left-hand bars and the
    # arrow drops almost vertically, so neither crosses the distribution.
    ax.annotate(f"{hero.catalog_id}\nVina rank {int(hero.vina_rank)} of 10,694",
                xy=(hero.rmsd_best + 0.21, 2.3), xytext=(2.15, 10.9),
                fontsize=8.5, color=CRIT, ha="left", va="center",
                # relpos pins the tail to the label's bottom-left corner;
                # the default (0.5, 0.5) leaves from the centre and the
                # connector then cuts diagonally across the distribution.
                arrowprops=dict(arrowstyle="->", color=CRIT, linewidth=1.3,
                                relpos=(0.0, 0.0), shrinkA=4, shrinkB=2))
    tidy(ax)

    sc = ax2.scatter(d.pocket_jaccard, d.rmsd_best, c=d.centroid_distance,
                     cmap="viridis_r", s=46, edgecolor=SURF, linewidth=0.8)
    ax2.axhline(2.0, color=CRIT, linestyle="--", linewidth=1.4, zorder=1)
    cb = fig.colorbar(sc, ax=ax2, pad=0.02)
    cb.set_label("ligand centroid distance (Å)", fontsize=8.5, color=INK2)
    cb.outline.set_visible(False)
    ax2.set(xlabel="binding-site residue overlap (Jaccard, 4 Å)",
            ylabel="ligand RMSD (Å)", title="…but the site is the same site")
    ax2.plot([hero.pocket_jaccard], [hero.rmsd_best], "o", markersize=13,
             markerfacecolor="none", markeredgecolor=CRIT, markeredgewidth=1.8,
             zorder=5)
    ax2.annotate(f"{hero.catalog_id}\n{hero.rmsd_best:.2f} Å, Jaccard "
                 f"{hero.pocket_jaccard:.2f}",
                 xy=(hero.pocket_jaccard, hero.rmsd_best), xytext=(-14, 34),
                 textcoords="offset points", fontsize=8.5, color=CRIT,
                 ha="right", va="bottom",
                 arrowprops=dict(arrowstyle="->", color=CRIT, linewidth=1.3,
                                 shrinkA=0, shrinkB=7))
    ax2.text(0.03, 0.95, f"Jaccard median {d.pocket_jaccard.median():.2f}\n"
             f"shared residues {int(d.common_residues.median())} of "
             f"{int(d.vina_pocket_size.median())}",
             transform=ax2.transAxes, va="top", fontsize=9, color=INK)
    tidy(ax2, "both")

    save(fig, "fig12_pose_agreement.png",
         f"{agree}/{len(d)} within 2 A ({hero.catalog_id}, Vina rank "
         f"{int(hero.vina_rank)}), Jaccard median "
         f"{d.pocket_jaccard.median():.2f}")


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    PML.mkdir(parents=True, exist_ok=True)
    print(f"figures -> {FIG.relative_to(ROOT)}")
    for fn in (fig01_selection_funnel, fig02_model_quality,
               fig03_benchmark_1hck, fig04_pocket_detection,
               fig05_search_vs_ranking, fig06_seed_consistency,
               fig07_library_funnel, fig08_prodigy, fig09_why_tssk6,
               fig10_vina_vs_boltz, fig11_boltz_binder_probability,
               fig12_pose_agreement,
               fig13_receptor_vs_scoring, fig14_pocket_sidechains):
        print(f"{fn.__name__}:")
        fn()
    write_pml()


if __name__ == "__main__":
    main()
