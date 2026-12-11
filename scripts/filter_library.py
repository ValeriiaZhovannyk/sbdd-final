"""Stage 13: filter the Enamine library into one screen set per target.

Two stages, and they are different kinds of claim:

1. **A shared lead-like filter**, identical for every target. This is about
   compound quality, not about any particular kinase.
2. **A per-target size cap**, from the measured pocket volume. This is a *size
   proxy*, one number per molecule - not a shape or fit test. Real geometric
   fitting is what Vina does. The cap only avoids spending compute on molecules
   obviously too large for a given site. Do not describe it as a geometric
   filter in the report.

Because only the cap varies, the per-target sets come out **nested**, not
disjoint. Each target docks its own set anyway, so the cap only changes how many
ligands that run processes.

### Why these thresholds and not the AKT1 ones

A previous AKT1 screen of this same library used MW 300-450, cLogP 1.5-3.8,
logS > -4.5, HBD 1-3, HBA 3-7, TPSA 50-100, RotBonds <= 6. Applied here that
keeps 3,858 of 24,000 (16%). Two reasons it is not reused as-is:

- **Its target-specific criteria earn almost nothing on this library.** HBD
  removes 441 compounds at the margin and HBA removes 70, because Enamine has
  already pre-selected for hinge binding - 91.5% and 96% pass before filtering.
  The cut is really made by cLogP (2,847) and logS (3,237), which are generic
  lead-likeness and solubility and would be identical for any kinase. HBA is
  dropped here for earning its 70; HBD >= 1 is kept, because a hinge donor is a
  real structural requirement and every one of our five targets shows the
  canonical pair (see HINGE below).
- **cLogP 1.5-3.8 is tight for kinase chemotypes** - it would reject a
  sorafenib-like compound at ~4.1. Relaxed to 1.0-4.5 here.

### Why the size cap has a floor at ATP

fpocket volumes for our five ATP pockets span 2.7x (CDK20 753 A^3 to TSSK6
2069 A^3), which is the honest reason to vary the cap. But a naive
`0.55 * volume / 20 A^3 per heavy atom` gives CDK20 a ceiling of ~21 heavy
atoms - **below the library's median of 24, and contradicted by our own
structures**, since ATP itself (31 heavy atoms) is co-folded into that pocket
and passes QC. The apo volume understates a cleft that opens on binding.

So the cap is floored at ATP's own heavy-atom count: a site that demonstrably
holds ATP can hold a 31-heavy-atom ligand. Treat the volumes as a ranking of
which targets are tight, not as absolute capacities.

Output: results/library_filter.csv            (full audit, one row per compound)
        data/enamine/screen_sets/<SYMBOL>.csv (the IDs to dock for that target)
"""
import glob
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[1]
OUT_CSV = ROOT / "results/library_filter.csv"
PREP_CSV = ROOT / "results/ligand_library_prep.csv"
SETS_DIR = ROOT / "data/enamine/screen_sets"
SEARCH = ["data/enamine", "data/raw/ligands_raw"]

# Shared lead-like filter. AKT1's values in the comment, for the report's
# methods section.
CLOGP = (1.0, 4.5)      # AKT1 used 1.5-3.8; too tight for kinase chemotypes
LOGS_MIN = -5.0         # AKT1 used -4.5
TPSA = (50.0, 120.0)    # AKT1 used 50-100 (Veber window)
ROTB_MAX = 8            # AKT1 used <= 6
HBD = (1, 3)            # unchanged: >= 1 is a real hinge requirement
MW = (250.0, 500.0)     # wide here; the per-target cap does the size work
# HBA deliberately not applied - it removes 70 compounds at the margin.

ATP_HEAVY_ATOMS = 31    # the floor for every target's cap
VOL_PER_HEAVY_ATOM = 20.0   # A^3, typical for organics
OCCUPANCY = 0.55            # a well-packed ligand fills roughly this much

# fpocket Volume of each target's ATP pocket (results/fpocket/<S>_apo_out), and
# the hinge pair observed in the co-folded model (results/af3_qc.csv). The hinge
# residue is the analogue of AKT1's Ala230 and differs per target - quote these,
# not AKT1's, in the report.
POCKETS = {
    "TSSK6":  {"volume": 2069, "hinge_nh": "Ala93",  "hinge_co": "Glu91"},
    "CDK20":  {"volume":  753, "hinge_nh": "Met84",  "hinge_co": "Glu82"},
    "PDIK1L": {"volume": 1617, "hinge_nh": "Cys122", "hinge_co": "Asp120"},
    "SBK2":   {"volume": 1281, "hinge_nh": "Val140", "hinge_co": "Glu138"},
    "CDK2":   {"volume": 1055, "hinge_nh": "Leu83",  "hinge_co": "Glu81"},
}


def find_csv() -> Path:
    for rel in SEARCH:
        hits = sorted(glob.glob(str(ROOT / rel / "*.csv")))
        if hits:
            return Path(hits[0])
    raise SystemExit(f"no library CSV found under {' or '.join(SEARCH)}")


def heavy_atom_cap(volume: float) -> int:
    """Pocket volume -> heavy-atom ceiling, floored at ATP's own count."""
    raw = OCCUPANCY * volume / VOL_PER_HEAVY_ATOM
    return max(ATP_HEAVY_ATOMS, int(round(raw)))


def main():
    csv = find_csv()
    df = pd.read_csv(csv, skiprows=1)     # line 1 is Excel's "sep=," hint
    for c in ["MW", "MW (desalted)", "ClogP", "logS", "HBD", "HBA", "TPSA",
              "RotBonds"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    # Heavy atoms of the parent, since the salt is stripped before docking, and
    # the desalted MW for the same reason.
    RDLogger.DisableLog("rdApp.*")
    chooser = rdMolStandardize.LargestFragmentChooser()
    heavy = []
    for smi in df.SMILES:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            heavy.append(np.nan)
            continue
        if "." in smi:
            mol = chooser.choose(mol)
        heavy.append(mol.GetNumHeavyAtoms())
    df["heavy_atoms"] = heavy
    mw = df["MW (desalted)"]

    checks = {
        "hbd": df.HBD.between(*HBD),
        "clogp": df.ClogP.between(*CLOGP),
        "logs": df.logS > LOGS_MIN,
        "tpsa": df.TPSA.between(*TPSA),
        "rotb": df.RotBonds <= ROTB_MAX,
        "mw": mw.between(*MW),
    }

    # You can only dock what was actually built. prepare_ligand_library.py fails
    # to embed a handful of compounds (44 of 24,000 on the current library, 11
    # of them inside pass_core), and without this check the screen sets would
    # name ligands that have no 3D structure - they would vanish silently in the
    # docking run and every "screened N compounds" figure would be wrong.
    # Kept separate from pass_core so the funnel still reports chemistry and
    # availability as different things.
    if PREP_CSV.exists():
        prep = pd.read_csv(PREP_CSV)
        built = set(prep.loc[prep.status == "ok", "catalog_id"])
        df["has_3d"] = df["Catalog ID"].isin(built)
        print(f"3D structures available: {int(df.has_3d.sum())} of {len(df)} "
              f"({len(df) - int(df.has_3d.sum())} failed to embed)")
    else:
        df["has_3d"] = True
        print(f"WARNING: {PREP_CSV.relative_to(ROOT)} not found - selecting "
              "without checking that a 3D structure exists. Re-run this script "
              "after prepare_ligand_library.py.")
    for name, mask in checks.items():
        df[f"pass_{name}"] = mask.fillna(False)
    df["pass_core"] = np.logical_and.reduce([df[f"pass_{n}"] for n in checks])

    print(f"library: {csv.relative_to(ROOT)}  ({len(df)} compounds)\n")
    print("shared lead-like filter")
    print(f"{'criterion':12s} {'passes':>7s} {'%':>7s} {'marginal':>9s}")
    for name, mask in checks.items():
        others = np.logical_and.reduce(
            [df[f"pass_{n}"] for n in checks if n != name])
        marginal = int(others.sum() - df.pass_core.sum())
        print(f"  {name:10s} {int(mask.sum()):7d} {100 * mask.mean():6.1f}% "
              f"{marginal:9d}")
    print(f"\n  pass_core   {int(df.pass_core.sum()):7d} "
          f"{100 * df.pass_core.mean():6.1f}%")

    SETS_DIR.mkdir(parents=True, exist_ok=True)
    print(f"\nper-target size cap (floor = ATP's {ATP_HEAVY_ATOMS} heavy atoms)")
    print(f"{'target':8s} {'vol A^3':>8s} {'raw cap':>8s} {'cap':>5s} "
          f"{'floored':>8s} {'selected':>9s} {'% of core':>10s}  hinge")
    summary = []
    for sym, info in sorted(POCKETS.items(), key=lambda kv: -kv[1]["volume"]):
        raw = OCCUPANCY * info["volume"] / VOL_PER_HEAVY_ATOM
        cap = heavy_atom_cap(info["volume"])
        sel = df.pass_core & df.has_3d & (df.heavy_atoms <= cap)
        df[f"select_{sym}"] = sel
        out = df.loc[sel, ["Catalog ID", "SMILES", "MW (desalted)", "ClogP",
                           "logS", "HBD", "HBA", "TPSA", "RotBonds",
                           "heavy_atoms"]]
        out.to_csv(SETS_DIR / f"{sym}.csv", index=False)
        print(f"{sym:8s} {info['volume']:8d} {raw:8.0f} {cap:5d} "
              f"{str(raw < ATP_HEAVY_ATOMS):>8s} {int(sel.sum()):9d} "
              f"{100 * sel.sum() / df.pass_core.sum():9.1f}%  "
              f"{info['hinge_nh']}/{info['hinge_co']}")
        summary.append((sym, int(sel.sum())))

    # Trimmed audit: catalog ID, size, and the pass/select flags as 0/1. The
    # SMILES and the two REAL-analog URL columns are ~3.8 MB of the 6.6 MB and
    # are reproducible from the library CSV by joining on Catalog ID; the
    # per-target files under data/enamine/screen_sets/ carry the full
    # properties for actual use. This file exists to show how the funnel was
    # applied, which the flags alone record.
    flags = [c for c in df.columns if c.startswith(("pass_", "select_"))]
    audit = df[["Catalog ID", "heavy_atoms"]].copy()
    audit["has_3d"] = df.has_3d.astype("int8")
    for c in flags:
        audit[c] = df[c].astype("int8")
    audit.to_csv(OUT_CSV, index=False)

    sizes = {s: n for s, n in summary}
    order = sorted(sizes, key=lambda s: sizes[s])
    nested = all(
        set(df.loc[df[f"select_{order[i]}"], "Catalog ID"]) <=
        set(df.loc[df[f"select_{order[i + 1]}"], "Catalog ID"])
        for i in range(len(order) - 1))
    print(f"\nsets are nested (only the cap varies): {nested}")
    print(f"smallest set {order[0]} ({sizes[order[0]]}), "
          f"largest {order[-1]} ({sizes[order[-1]]})")
    print("\nCDK2 is included as the screen's positive control: it is the one "
          "target whose\nhits can be checked against known chemistry in ChEMBL.")
    print(f"\nSaved {OUT_CSV}")
    print(f"Saved per-target sets to {SETS_DIR}")


if __name__ == "__main__":
    main()
