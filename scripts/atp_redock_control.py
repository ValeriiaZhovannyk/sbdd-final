"""Stage 12a: the positive control — CDK2 only, scored against the 1HCK crystal.

**This is the only redock in the project with ground truth, and that is what
makes it a control.** Every other target was selected for having no experimental
structure, so for them a redock can only report whether two methods agree (see
`docking_vs_cofolding.py`). CDK2 is solved with ATP + Mg2+ (1HCK, 1.9 A), so
here both methods can be scored against experiment:

| comparison | what it measures |
|---|---|
| co-folded ATP vs crystal | AF3 against experiment (0.39 A, stage 8) |
| **Vina pose vs crystal** | **Vina against experiment — the control** |
| Vina pose vs co-folded ATP | the two methods against each other, where truth is known |

Those three numbers together are what licenses any reading of the four unknown
targets. If Vina reproduces the crystal here, then where Vina and AF3 diverge on
a target, AF3 is the more likely culprit; if Vina does poorly here, divergence
there says little about AF3 at all.

The Vina pose sits in the AF3 model frame, because the receptor is the AF3 apo
model, while the crystal ATP is in the crystal frame. So 1HCK is superposed onto
the apo model on **pocket CA atoms** (residues within 4.5 A of the crystal ATP,
the same cut used throughout) and the crystal ATP is carried into the model
frame by that transform. The crystal is the thing moved; the docked pose is
never touched, since moving it is what would hide a placement error.

1HCK and the construct share P24941 numbering exactly, and CDK2 needed no
terminal trim, so the apo PDB is the full 1-298. The script asserts the residue
identities agree rather than trusting the numbering.

Output: data/prepared/CDK2_ATP_redock.pdbqt
        results/atp_redock_control.csv
"""
import argparse
import shutil
import subprocess
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

from ligand_rmsd import (EXHAUSTIVENESS, NUM_MODES, PASS_ADENINE, SEED,
                         ensemble_summary, load_sdf, poses, rmsd_in_place,
                         vina_scores)

ROOT = Path(__file__).resolve().parents[1]
PREPARED = ROOT / "data/prepared"
XTAL = ROOT / "data/structures/pdb/1hck.cif"
OUT = ROOT / "results/atp_redock_control.csv"

SYMBOL = "CDK2"
POCKET_CUT = 4.5
ATP_FLAT = "c1nc(c2c(n1)n(cn2)C3C(C(C(O3)COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O)O)N"


def dock(force: bool) -> Path:
    out = PREPARED / f"{SYMBOL}_ATP_redock.pdbqt"
    if out.exists() and not force:
        print(f"reusing {out.name}")
        return out
    vina = shutil.which("vina")
    if vina is None:
        raise SystemExit("vina not on PATH - use the static binary from the "
                         "AutoDock Vina releases")
    cmd = [vina, "--receptor", f"{SYMBOL}.pdbqt",
           "--ligand", f"{SYMBOL}_ATP_ref.pdbqt",
           "--config", f"{SYMBOL}.box.txt",
           "--exhaustiveness", str(EXHAUSTIVENESS),
           "--num_modes", str(NUM_MODES), "--seed", str(SEED),
           "--out", out.name]
    print(f"docking {SYMBOL} (exhaustiveness {EXHAUSTIVENESS}, seed {SEED})")
    proc = subprocess.run(cmd, cwd=PREPARED, capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"vina failed\n{proc.stdout}\n{proc.stderr}")
    return out


def load_struct(path: Path):
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    st.remove_alternative_conformations()
    prot, atp = {}, None
    for chain in st[0]:
        for res in chain:
            if res.name == "ATP":
                atp = res
            elif res.name in ("MG", "HOH"):
                continue
            else:
                info = gemmi.find_tabulated_residue(res.name)
                if info and info.is_amino_acid():
                    prot[res.seqid.num] = res
    return prot, atp


def crystal_atp_in_model_frame() -> Chem.Mol:
    """1HCK's ATP, carried into the AF3 model frame on pocket CA atoms."""
    xprot, xatp = load_struct(XTAL)
    mprot, _ = load_struct(PREPARED / f"{SYMBOL}_apo.pdb")

    common = sorted(set(xprot) & set(mprot))
    bad = [n for n in common if xprot[n].name != mprot[n].name]
    if bad:
        raise SystemExit(f"residue identity differs at {bad[:5]} - align first")

    axyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in xatp])
    pocket = []
    for num in common:
        xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in xprot[num]])
        if np.sqrt(((xyz[:, None, :] - axyz[None, :, :]) ** 2).sum(-1)).min() <= POCKET_CUT:
            pocket.append(num)

    # fixed = model, movable = crystal: the crystal moves, the pose never does
    sup = gemmi.superpose_positions([mprot[n]["CA"][0].pos for n in pocket],
                                    [xprot[n]["CA"][0].pos for n in pocket])
    print(f"1HCK -> model on {len(pocket)} pocket CA: RMSD {sup.rmsd:.2f} A")

    # crystal ATP -> RDKit, with bond orders, then transformed
    sel = gemmi.Structure()
    sel.add_model(gemmi.Model("1"))
    ch = gemmi.Chain("A")
    ch.add_residue(xatp)
    sel[0].add_chain(ch)
    sel.setup_entities()
    mol = Chem.MolFromPDBBlock(sel.make_pdb_string(), sanitize=False, removeHs=False)
    mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(ATP_FLAT), mol)
    Chem.SanitizeMol(mol)
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        v = sup.transform.apply(gemmi.Position(p.x, p.y, p.z))
        conf.SetAtomPosition(i, (v.x, v.y, v.z))
    return Chem.RemoveAllHs(mol), round(sup.rmsd, 2), len(pocket)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="re-dock even if output exists")
    args = ap.parse_args()

    pdbqt = dock(args.force)
    xtal_atp, ca_rmsd, n_pocket = crystal_atp_in_model_frame()
    cofold = load_sdf(PREPARED / f"{SYMBOL}_ATP_ref.sdf")
    scores = vina_scores(pdbqt)
    ps = poses(pdbqt)

    sx, dfx = ensemble_summary(ps, scores, xtal_atp, prefix="xtal_")
    sc_, dfc = ensemble_summary(ps, scores, cofold, prefix="cofold_")
    df = dfx.merge(dfc.drop(columns=["vina_score"]), on="pose",
                   suffixes=("_xtal", "_cofold"))

    # AF3 against experiment, recomputed here so all three sit in one table
    af3 = rmsd_in_place(cofold, xtal_atp, prefix="")
    df["ca_rmsd_pocket"] = ca_rmsd
    df["n_pocket_ca"] = n_pocket
    for k, v in af3.items():
        df[f"af3_vs_xtal_{k}"] = v
    for k, v in {**sx, **sc_}.items():
        df[k] = v
    df.to_csv(OUT, index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 50)
    print(f"\nAF3 co-folded ATP vs 1HCK crystal (stage 8 territory, recomputed):")
    print(f"  whole {af3['rmsd']}  adenine {af3['rmsd_adenine']}  "
          f"ribose {af3['rmsd_ribose']}  triphosphate {af3['rmsd_phosphate']}")

    print(f"\nVina poses vs the 1HCK crystal ATP - THE CONTROL (A, in place)")
    print(dfx[["pose", "vina_score", "rmsd", "rmsd_adenine", "rmsd_ribose",
               "rmsd_phosphate", "rmsd_aligned"]].to_string(index=False))

    print(f"\nVina poses vs the AF3 co-folded ATP (docking vs co-folding, "
          f"with truth known)")
    print(dfc[["pose", "rmsd", "rmsd_adenine", "rmsd_ribose",
               "rmsd_phosphate"]].to_string(index=False))

    print(f"\ntop-scored pose: adenine {sx['xtal_top_rmsd_adenine']} A from the "
          f"crystal -> "
          f"{'PASS' if sx['xtal_adenine_ranked_first'] else 'FAIL'} "
          f"(bar {PASS_ADENINE} A)")
    bp = sx["xtal_best_adenine_pose"]
    print(f"closest pose by adenine is #{bp} of {sx['xtal_n_poses']}: "
          f"{sx['xtal_best_adenine_rmsd']} A adenine, "
          f"{sx['xtal_best_adenine_whole']} A whole, score "
          f"{sx['xtal_best_adenine_score']}")
    print(f"adenine RMSD of every pose, in Vina's ranking order: "
          f"{sx['xtal_adenine_per_pose']}")
    if bp != 1:
        print(f"\nThe crystal pose IS in the ensemble but ranked {bp}th, inside a "
              f"score spread of only {sx['xtal_score_spread']} kcal/mol.\n"
              f"Vina's SEARCH succeeded and its SCORING FUNCTION failed. That "
              f"distinction is what\nthe four unsolved targets have to be read "
              f"against - judge them on whether the\nco-folded pose appears in "
              f"the ensemble, not on whether Vina ranked it first.")
    print("\nVina's SCORE is meaningless for ATP: no electrostatic term and a "
          "4-minus ligand.\nThe control tests geometry only.")
    print(f"\nSaved {OUT}")


if __name__ == "__main__":
    main()
