"""Stage 11: receptor PDBQT, docking boxes and the reference ligand PDBQT.

Wraps the Meeko CLI commands documented in CLAUDE.md rather than reimplementing
them, so the two cannot drift apart, and records what came out:

    mk_prepare_receptor.py --read_pdb <tag>_apo.pdb -o <tag> -p -v \\
        --box_enveloping <tag>_ATP_ref.sdf --padding <n>
    mk_prepare_ligand.py -i <tag>_ATP_ref.sdf -o <tag>_ATP_ref.pdbqt

**Two boxes per target, from the same receptor.** Padding 5 (`<tag>.box.txt`)
for the ATP redocking control, where the box only has to hold ATP and a tight
box makes the control a sharper test. Padding 8 (`<tag>_p8.box.txt`) for the
Enamine screen, where ligands differ in size and shape from ATP and need room
to find their own pose. The receptor PDBQT does not depend on the padding, so it
is written once, during the padding-5 pass.

**The box comes from the co-folded ATP** (`--box_enveloping`), not from pocket
detection. P2Rank and fpocket were an independent check that the site is the
right one; they do not feed the box. Say that in the report.

No separate pdb2pqr step: Meeko 0.8 protonates and assigns Gasteiger charges
itself. The apo PDBs carry no hydrogens and that is fine.

Output: data/prepared/<tag>.pdbqt, <tag>.box.txt, <tag>_p8.box.txt,
        <tag>_ATP_ref.pdbqt
        results/docking_prep.csv
"""
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
JOBS = ROOT / "results/af3_jobs_biology.csv"
PREPARED = ROOT / "data/prepared"
OUT = ROOT / "results/docking_prep.csv"

PADDING_CONTROL = 5    # ATP redocking control
PADDING_SCREEN = 8     # Enamine screen


def tool(name: str) -> str:
    path = shutil.which(name)
    if path is None:
        raise SystemExit(f"{name} not on PATH - run under `uv run`, "
                         "or `uv add meeko`")
    return path


def run(cmd: list[str]) -> None:
    proc = subprocess.run(cmd, cwd=PREPARED, capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"failed: {' '.join(cmd)}\n{proc.stdout}\n{proc.stderr}")


def read_box(path: Path) -> dict:
    vals = {}
    for line in path.read_text().splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            vals[k.strip()] = float(v)
    return vals


def ligand_extent(sdf: Path) -> np.ndarray:
    """Bounding-box side lengths of the reference ligand, for sanity."""
    mol = Chem.MolFromMolFile(str(sdf), removeHs=False)
    xyz = mol.GetConformer().GetPositions()
    return np.ptp(xyz, axis=0)   # NumPy 2 removed ndarray.ptp


def prepare(symbol: str, role: str) -> dict:
    apo = f"{symbol}_apo.pdb"
    sdf = f"{symbol}_ATP_ref.sdf"
    recv = tool("mk_prepare_receptor.py")
    lig = tool("mk_prepare_ligand.py")

    # padding 5: receptor PDBQT + the control box
    run([recv, "--read_pdb", apo, "-o", symbol, "-p", "-v",
         "--box_enveloping", sdf, "--padding", str(PADDING_CONTROL)])
    # padding 8: screen box only, same receptor
    run([recv, "--read_pdb", apo, "-o", f"{symbol}_p8", "-v",
         "--box_enveloping", sdf, "--padding", str(PADDING_SCREEN)])
    run([lig, "-i", sdf, "-o", f"{symbol}_ATP_ref.pdbqt"])

    b5 = read_box(PREPARED / f"{symbol}.box.txt")
    b8 = read_box(PREPARED / f"{symbol}_p8.box.txt")
    ext = ligand_extent(PREPARED / sdf)
    pdbqt = (PREPARED / f"{symbol}.pdbqt").read_text().splitlines()
    ligqt = (PREPARED / f"{symbol}_ATP_ref.pdbqt").read_text().splitlines()

    vol5 = b5["size_x"] * b5["size_y"] * b5["size_z"]
    vol8 = b8["size_x"] * b8["size_y"] * b8["size_z"]
    return {
        "symbol": symbol, "role": role,
        "receptor_atoms": sum(l.startswith(("ATOM", "HETATM")) for l in pdbqt),
        "ligand_atoms": sum(l.startswith(("ATOM", "HETATM")) for l in ligqt),
        # TORSDOF is the rotatable-bond count Vina searches over
        "ligand_torsions": next((int(l.split()[1]) for l in ligqt
                                 if l.startswith("TORSDOF")), None),
        "atp_extent_x": round(float(ext[0]), 1),
        "atp_extent_y": round(float(ext[1]), 1),
        "atp_extent_z": round(float(ext[2]), 1),
        "box5_center": f"{b5['center_x']:.2f},{b5['center_y']:.2f},{b5['center_z']:.2f}",
        "box5_size": f"{b5['size_x']:.1f},{b5['size_y']:.1f},{b5['size_z']:.1f}",
        "box5_volume": round(vol5),
        "box8_size": f"{b8['size_x']:.1f},{b8['size_y']:.1f},{b8['size_z']:.1f}",
        "box8_volume": round(vol8),
        "box8_over_box5": round(vol8 / vol5, 2),
    }


def main():
    jobs = pd.read_csv(JOBS)
    rows = [prepare(j.Symbol, j.role) for _, j in jobs.iterrows()]
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    print(f"Meeko CLI, padding {PADDING_CONTROL} (control) and "
          f"{PADDING_SCREEN} (screen). Box from the co-folded ATP, not from "
          "pocket detection.\n")
    print(df[["symbol", "role", "receptor_atoms", "ligand_atoms",
              "ligand_torsions", "box5_center", "box5_size", "box5_volume",
              "box8_size", "box8_volume", "box8_over_box5"]].to_string(index=False))
    print("\nATP bounding box (A), for scale against the padding-5 box:")
    for _, r in df.iterrows():
        print(f"  {r.symbol:8s} {r.atp_extent_x} x {r.atp_extent_y} x {r.atp_extent_z}")
    if df.ligand_torsions.nunique() == 1:
        print(f"\nAll five reference ligands: {df.ligand_atoms.iloc[0]} atoms, "
              f"{df.ligand_torsions.iloc[0]} active torsions - same molecule, "
              "as it should be.")
    print(f"\nSaved {OUT}")


if __name__ == "__main__":
    main()
