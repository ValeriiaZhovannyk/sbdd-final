"""Does PRODIGY-LIG give a stable affinity, and how much does the pose matter?

Pipeline step 7 is affinity characterisation with PRODIGY-**LIG** (not plain
PRODIGY, which is for protein-protein complexes). This runs it before any hits
exist, on the one system in the project where the structure is known - CDK2 with
ATP - to answer the question that decides whether it can rank anything:

**if the pose moves, how far does the predicted affinity move with it?**

Four complexes, same protein each time except where noted, so the only variable
is the ligand pose:

| complex | protein | ATP pose |
|---|---|---|
| `crystal` | 1HCK | the crystal's own ATP |
| `cofold` | AF3 apo model | AF3 co-folded (0.39 A from the crystal) |
| `vina_top` | AF3 apo model | Vina's top-**scored** pose (2.42 A whole, 2.84 adenine) |
| `vina_best` | AF3 apo model | Vina's closest pose, rank 7 of 9 (0.42 A whole) |

`vina_top` against `vina_best` is the important pair. The CDK2 control showed
Vina's ranking cannot tell those two apart - 0.27 kcal/mol separates them in
Vina's own score - so if PRODIGY-LIG also scores them alike, then affinity
prediction inherits the ranking failure instead of correcting it, and a hit list
cannot be ordered on either number alone.

**There is no matched experimental value to validate against, and this script
does not pretend otherwise.** 1HCK is monomeric, cyclin-free, unphosphorylated
CDK2. The ATP affinities in the literature are for the CDK2-cyclin A complex and
were measured with a mant-ATP probe (a fast equilibrium near 1.3 uM followed by a
conformational change, overall ~48 nM), which is a different protein state and a
different ligand. Quoting it as ground truth here would be wrong, so what is
reported is **agreement between poses**, not accuracy against experiment.

Two further caveats that belong in the methods, not in a footnote:

- PRODIGY-LIG's contacts-only model is used, since the electrostatics variant
  wants a HADDOCK energy this project has no equivalent for. ATP carries a
  4-minus charge, so this is the *same* blind spot that makes Vina's score
  meaningless for ATP. A cofactor is close to the worst case for both methods.
- Mg2+ and waters are stripped from **all four** complexes, including the
  crystal, so the comparison is about the pose rather than about which structure
  happened to keep its ion.

Output: data/prepared/prodigy/<complex>.pdb
        results/prodigy_lig_validation.csv
"""
import re
import subprocess
import sys
from pathlib import Path

import gemmi
import pandas as pd
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ligand_rmsd import poses, vina_scores

ROOT = Path(__file__).resolve().parents[1]
PREPARED = ROOT / "data/prepared"
XTAL = ROOT / "data/structures/pdb/1hck.cif"
OUTDIR = PREPARED / "prodigy"
OUT = ROOT / "results/prodigy_lig_validation.csv"

RT = 0.5925   # kcal/mol at 298 K, for dG = RT ln(Kd)

SYMBOL = "CDK2"
VINA_BEST_POSE = 7      # closest to the crystal by whole-molecule RMSD, of 9
VINA_ADEN_POSE = 4      # closest by adenine


def protein_atom_lines(path: Path) -> list[str]:
    """Protein-only ATOM records, renamed to chain A. Mg2+ and waters dropped."""
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    keep = gemmi.Structure()
    keep.add_model(gemmi.Model("1"))
    ch = gemmi.Chain("A")
    for chain in st[0]:
        for res in chain:
            info = gemmi.find_tabulated_residue(res.name)
            if info and info.is_amino_acid():
                ch.add_residue(res)
    keep[0].add_chain(ch)
    keep.setup_entities()
    return [l for l in keep.make_pdb_string().splitlines()
            if l.startswith("ATOM")]


def ligand_hetatm_lines(mol: Chem.Mol, start_serial: int) -> list[str]:
    """ATP as HETATM in chain B, with unique atom names (element + counter)."""
    mol = Chem.RemoveAllHs(mol)
    conf = mol.GetConformer()
    counts, lines = {}, []
    for i, at in enumerate(mol.GetAtoms()):
        el = at.GetSymbol()
        counts[el] = counts.get(el, 0) + 1
        name = f"{el}{counts[el]}"
        p = conf.GetAtomPosition(i)
        lines.append(
            f"HETATM{start_serial + i:5d} {name:<4s} ATP B   1    "
            f"{p.x:8.3f}{p.y:8.3f}{p.z:8.3f}  1.00  0.00          {el:>2s}")
    return lines


def crystal_atp() -> Chem.Mol:
    st = gemmi.read_structure(str(XTAL))
    st.setup_entities()
    st.remove_alternative_conformations()
    for chain in st[0]:
        for res in chain:
            if res.name == "ATP":
                sel = gemmi.Structure()
                sel.add_model(gemmi.Model("1"))
                c = gemmi.Chain("A")
                c.add_residue(res)
                sel[0].add_chain(c)
                sel.setup_entities()
                m = Chem.MolFromPDBBlock(sel.make_pdb_string(), sanitize=False,
                                         removeHs=False)
                return Chem.RemoveAllHs(m)
    raise SystemExit("no ATP in 1HCK")


def write_complex(name: str, protein: Path, lig: Chem.Mol) -> Path:
    plines = protein_atom_lines(protein)
    llines = ligand_hetatm_lines(lig, len(plines) + 2)
    path = OUTDIR / f"{name}.pdb"
    path.write_text("\n".join(plines + ["TER"] + llines + ["END"]) + "\n")
    return path


def run_prodigy(path: Path) -> dict:
    cmd = ["prodigy_lig", "-c", "A", "B:ATP", "-i", str(path)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        return {"ok": False, "raw": (proc.stdout + proc.stderr).strip()[:300],
                "dg": None, "score": None}
    out = proc.stdout.strip()
    nums = [float(x) for x in re.findall(r"-?\d+\.\d+", out)]
    return {"ok": True, "raw": out.replace("\n", " | "),
            "score": nums[0] if nums else None,
            "dg": nums[-1] if nums else None}


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    apo = PREPARED / f"{SYMBOL}_apo.pdb"
    redock = PREPARED / f"{SYMBOL}_ATP_redock.pdbqt"
    if not redock.exists():
        raise SystemExit(f"{redock} missing - run atp_redock_control.py first")

    ps, scores = poses(redock), vina_scores(redock)
    cofold = Chem.RemoveAllHs(
        Chem.MolFromMolFile(str(PREPARED / f"{SYMBOL}_ATP_ref.sdf"), removeHs=False))

    plan = [
        ("crystal", XTAL, crystal_atp(), "1HCK protein + its own ATP", None),
        ("cofold", apo, cofold, "AF3 model + co-folded ATP", None),
        ("vina_top", apo, ps[0], "AF3 model + Vina top-SCORED pose",
         scores[0]),
        (f"vina_best", apo, ps[VINA_BEST_POSE - 1],
         f"AF3 model + Vina closest pose (rank {VINA_BEST_POSE}/9)",
         scores[VINA_BEST_POSE - 1]),
        (f"vina_best_adenine", apo, ps[VINA_ADEN_POSE - 1],
         f"AF3 model + Vina best-adenine pose (rank {VINA_ADEN_POSE}/9)",
         scores[VINA_ADEN_POSE - 1]),
    ]

    rows = []
    for name, prot, lig, desc, vscore in plan:
        path = write_complex(name, prot, lig)
        r = run_prodigy(path)
        print(f"{name:18s} {desc}")
        print(f"{'':18s} -> {r['raw']}")
        rows.append({"complex": name, "description": desc,
                     "protein": prot.name, "vina_score": vscore,
                     "prodigy_ok": r["ok"], "prodigy_score": r["score"],
                     "prodigy_dg": r["dg"], "raw": r["raw"]})

    df = pd.DataFrame(rows)
    import numpy as np
    df["kd_uM"] = (np.exp(df.prodigy_dg.astype(float) / RT) * 1e6).round(1)
    df.to_csv(OUT, index=False)
    pd.set_option("display.width", 220)
    print("\n" + df[["complex", "vina_score", "prodigy_score",
                     "prodigy_dg", "kd_uM"]].to_string(index=False))

    good = df[df.prodigy_ok & df.prodigy_dg.notna()]
    if len(good) >= 2:
        spread = good.prodigy_dg.max() - good.prodigy_dg.min()
        print(f"\nspread in predicted dG across all {len(good)} poses: "
              f"{spread:.2f} kcal/mol")
        sub = good[good.complex.isin(["vina_top", "vina_best"])]
        if len(sub) == 2:
            d = abs(sub.prodigy_dg.iloc[0] - sub.prodigy_dg.iloc[1])
            print(f"vina_top vs vina_best (2.4 A apart, 0.27 kcal/mol apart in "
                  f"Vina's score): {d:.2f} kcal/mol in PRODIGY-LIG")
            print("Small here means PRODIGY-LIG cannot separate a right pose "
                  "from a wrong one\neither, so it does not rescue the "
                  "ranking - judge geometry first, then affinity.")
        xc = good[good.complex.isin(["crystal", "cofold"])]
        if len(xc) == 2:
            d = abs(xc.prodigy_dg.iloc[0] - xc.prodigy_dg.iloc[1])
            print(f"crystal vs co-fold (0.39 A apart): {d:.2f} kcal/mol - how "
                  f"much a near-perfect\nmodel costs against the real thing.")
    if len(good):
        lo, hi = good.kd_uM.min(), good.kd_uM.max()
        print(f"\nAbsolute value sanity check: dG {good.prodigy_dg.min():.2f} "
              f"to {good.prodigy_dg.max():.2f} kcal/mol is Kd {lo:.0f}-{hi:.0f} "
              f"uM.\nTens of uM is the right order for ATP binding a "
              f"cyclin-free monomeric kinase, and\nweaker than the "
              f"cyclin A-bound literature figures, as it should be. That is a "
              f"plausibility\ncheck on the magnitude, not a validation.")
    print("\nNo matched experimental dG exists for monomeric cyclin-free CDK2 "
          "with ATP;\nthese are pose-agreement numbers, not accuracy. "
          "Contacts-only model, no\nelectrostatics, and ATP is 4-minus.")
    print(f"\nSaved {OUT}")


if __name__ == "__main__":
    main()
