"""Export the coordinate files the report's structural panels need.

Writes into `results/figures/poster_figures/structures/`, which the ChimeraX
scripts next door open by relative path. Run this before rendering them.

Two panels need files that do not otherwise exist on disk:

- **The CDK2 benchmark overlay.** Both halves already exist
  (`data/structures/cdk2_model_0_on_1hck.cif`, already in the crystal frame, and
  the cached crystal) so they are only copied here, to keep the render script's
  inputs in one folder.
- **The Vina / Boltz-2 pose overlay for Z1872877364.** Neither half is a file
  anyone can open: the Vina pose lives inside a multi-model PDBQT that ChimeraX
  does not read, and the Boltz pose is in its own predicted complex's frame,
  which is not the receptor frame the Vina pose is in. Both are reconstructed
  here exactly as `boltz_vina_comparison.py` does it - same superposition, same
  pocket frame - so the picture shows the 1.94 A that the CSV reports, rather
  than a second, differently-derived number.

**The Boltz ligand is what moves, never the Vina pose.** Same rule as
`atp_redock_control.py`: moving a docked pose is what would hide a placement
error.
"""
from pathlib import Path
import shutil
import sys

import gemmi
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

sys.path.insert(0, str(Path(__file__).resolve().parent))
from boltz_vina_comparison import (  # noqa: E402
    BOLTZ, PRED, SCREEN, APO, FRAME_CUT,
    boltz_ligand_mol, kabsch, pocket_residues, protein_ca, transform,
)
from ligand_rmsd import poses, rmsd_in_place  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/figures/poster_figures/structures"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    # ---- the CDK2 benchmark overlay: both halves already in one frame -------
    for src in (ROOT / "data/structures/cdk2_model_0_on_1hck.cif",
                ROOT / "data/structures/pdb/1hck.cif"):
        if src.is_file():
            shutil.copy(src, OUT / src.name)
            print(f"  copied {src.name}")
        else:
            print(f"  MISSING {src.relative_to(ROOT)} - rerun "
                  "validate_cdk2_1hck.py")

    # ---- the hit: Vina pose and Boltz pose in the receptor frame ------------
    cmp_csv = pd.read_csv(ROOT / "results/boltz_vina_comparison.csv")
    hero = cmp_csv.loc[cmp_csv.rmsd_best.idxmin()]
    mapping = pd.read_csv(BOLTZ / "ligand_mapping.csv").set_index("catalog_id")
    smiles = mapping.at[hero.catalog_id, "smiles"]
    print(f"\n  hit: {hero.catalog_id} ({hero.boltz_id}), "
          f"CSV reports RMSD {hero.rmsd_best:.2f} A")

    apo = gemmi.read_structure(str(APO))
    apo.setup_entities()
    apo_chain = apo[0]["A"]
    apo_ca = protein_ca(apo_chain)

    atp = Chem.MolFromMolFile(str(ROOT / "data/prepared/TSSK6_ATP_ref.sdf"),
                              removeHs=False)
    frame_res = sorted(pocket_residues(
        apo_chain, atp.GetConformer().GetPositions(), FRAME_CUT) & set(apo_ca))

    st = gemmi.read_structure(
        str(PRED / hero.boltz_id / f"{hero.boltz_id}_model_0.cif"))
    st.setup_entities()
    bz_chain, bz_lig = st[0]["A"], st[0]["B"][0]
    bz_ca = protein_ca(bz_chain)

    pocket_shared = [n for n in frame_res if n in bz_ca]
    rot, mc, fc, ca_rmsd = kabsch(
        np.array([bz_ca[n][1] for n in pocket_shared]),
        np.array([apo_ca[n][1] for n in pocket_shared]))
    print(f"  pocket-frame superposition: {len(pocket_shared)} CA, "
          f"RMSD {ca_rmsd:.2f} A")

    bz_mol = transform(boltz_ligand_mol(bz_lig, smiles), rot, mc, fc)
    vina_pose = poses(SCREEN / "poses" / f"{hero.catalog_id}.pdbqt")[0]

    check = rmsd_in_place(vina_pose, bz_mol, parts={})["rmsd"]
    if abs(check - hero.rmsd_best) > 0.01:
        raise SystemExit(
            f"exported geometry gives RMSD {check:.2f} A but the CSV says "
            f"{hero.rmsd_best:.2f} A - the files would not show the "
            "number the report quotes")
    print(f"  re-measured from the exported coordinates: {check:.2f} A  OK")

    for mol, name in ((vina_pose, f"{hero.catalog_id}_vina_pose1.sdf"),
                      (bz_mol, f"{hero.catalog_id}_boltz_pose.sdf")):
        w = Chem.SDWriter(str(OUT / name))
        w.write(mol)
        w.close()
        print(f"  wrote {name}")

    # The receptor the Vina pose was docked into, so the panel has its pocket.
    shutil.copy(APO, OUT / APO.name)
    shutil.copy(ROOT / "data/prepared/TSSK6_ATP_ref.sdf",
                OUT / "TSSK6_ATP_ref.sdf")
    print(f"  copied {APO.name}, TSSK6_ATP_ref.sdf")
    print(f"\nstructures -> {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
