"""Stage 12c: is the mis-ranking Vina's scoring, or the AF3 receptor?

`atp_redock_control.py` docks ATP into the **AF3 apo model** and scores the
poses against the 1HCK crystal. It found the crystal pose present in Vina's
ensemble but not ranked first, and the project read that as *"Vina's search
succeeded and its scoring function failed"*. That reading assumed the receptor
was right. It is not an assumption the control tests, because the crystal is
only ever used as the RMSD reference - it is never docked into.

This script supplies the missing arm: the **same ligand, the same box, the same
settings, into a receptor built from 1HCK itself**. One variable.

| arm | receptor | what it isolates |
|---|---|---|
| `model` | `CDK2_apo.pdb`, the AF3 co-folded model | the published control, re-run here |
| `xtal`  | 1HCK's protein, superposed into the model frame | the receptor's contribution |

The published arm is re-run rather than read from
`results/atp_redock_control.csv` on purpose: `vina --seed` reproduces only for a
fixed binary **and** a fixed thread count, and the stored run used this
machine's core count at the time. Comparing a fresh crystal run against a stored
model run would quietly reintroduce a second variable. Both arms here run
`--cpu 1`, which is reproducible anywhere.

**Measured (2026-12-16), adenine RMSD against the 1HCK crystal ATP:**

| arm | exh | box | top pose | best in ensemble | its rank | ranked 1st |
|---|---|---|---|---|---|---|
| model | 32 | pad 5 | **2.92** | 0.34 | 4 of 9 | no |
| xtal  | 32 | pad 5 | **0.38** | 0.33 | 4 of 9 | **yes** |
| model | 8  | pad 8 | **2.83** | 0.37 | 2 of 3 | no |
| xtal  | 8  | pad 8 | **0.45** | 0.45 | 1 of 3 | **yes** |

**Given a crystal receptor, Vina ranks the correct pose first - at both search
strengths.** So the project's headline does not survive: what failed was not
primarily the scoring function but the receptor it was scoring in. The AF3
model's backbone is near-perfect in the pocket (0.36 A) and its co-folded ATP is
0.39 A from the crystal, yet its **side chains are 0.97 A out** - Thr14 1.99,
Phe82 1.82, Glu81 1.52, the last two being the hinge - and that is enough to
make a wrong pose score best. The second CSV records those per-residue numbers,
because they are the explanation and not a separate finding.

**Two caveats that belong in the write-up, not in a footnote.** Redocking ATP
into its own cognate crystal is **self-docking**, the most optimistic case in
the literature, so some of the crystal arm's success is the easiness of the
test. And this is one protein with one ligand: the direction is unambiguous, the
magnitude should not be generalised.

A third arm is run for the screen's real conditions - TSSK6 at exhaustiveness 8
in the padding-8 box - because an earlier hypothesis held that the screen's
larger box and lower exhaustiveness had under-powered the search. **It had not.**
TSSK6 recovers its co-folded ATP at 0.97 A ranked first, and CDK2 at the same
settings still finds the crystal pose (0.37 A, rank 2 of 3). Search strength is
not what ails the screen. That arm is scored against the co-folded ATP of its
own model, so it is a self-consistency check and not an accuracy one - the same
circularity `docking_vs_cofolding.py` warns about.

Output: data/prepared/CDK2xtal_apo.pdb, CDK2xtal.pdbqt (gitignored)
        results/crystal_receptor_control.csv
        results/pocket_sidechain_deviation.csv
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

from ligand_rmsd import ensemble_summary, load_sdf, poses, vina_scores

ROOT = Path(__file__).resolve().parents[1]
PREPARED = ROOT / "data/prepared"
XTAL = ROOT / "data/structures/pdb/1hck.cif"
OUT = ROOT / "results/crystal_receptor_control.csv"
OUT_SC = ROOT / "results/pocket_sidechain_deviation.csv"

POCKET_CUT = 4.5
ATP_FLAT = "c1nc(c2c(n1)n(cn2)C3C(C(C(O3)COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O)O)N"

# arm, receptor tag, ligand tag, box file, exhaustiveness, modes
ARMS = [
    ("CDK2_model_exh32", "CDK2",     "CDK2",  "CDK2.box.txt",     32, 9),
    ("CDK2_xtal_exh32",  "CDK2xtal", "CDK2",  "CDK2.box.txt",     32, 9),
    ("CDK2_model_exh8",  "CDK2",     "CDK2",  "CDK2_p8.box.txt",   8, 3),
    ("CDK2_xtal_exh8",   "CDK2xtal", "CDK2",  "CDK2_p8.box.txt",   8, 3),
    ("TSSK6_model_exh8", "TSSK6",    "TSSK6", "TSSK6_p8.box.txt",  8, 3),
]


def load_struct(path: Path):
    """Protein residues by number, plus the ATP residue if there is one."""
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
    return st, prot, atp


def pocket_and_transform():
    """1HCK -> AF3 model on pocket CA. Returns the transform and the residues.

    The crystal is what moves, as everywhere else in this project: moving the
    model instead would let a receptor error be absorbed by the fit.
    """
    _, xprot, xatp = load_struct(XTAL)
    _, mprot, _ = load_struct(PREPARED / "CDK2_apo.pdb")
    common = sorted(set(xprot) & set(mprot))
    bad = [n for n in common if xprot[n].name != mprot[n].name]
    if bad:
        raise SystemExit(f"residue identity differs at {bad[:5]} - align first")

    axyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in xatp])
    pocket = []
    for num in common:
        xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in xprot[num]])
        d = np.sqrt(((xyz[:, None, :] - axyz[None, :, :]) ** 2).sum(-1)).min()
        if d <= POCKET_CUT:
            pocket.append(num)
    sup = gemmi.superpose_positions([mprot[n]["CA"][0].pos for n in pocket],
                                    [xprot[n]["CA"][0].pos for n in pocket])
    return sup, pocket, xprot, mprot, xatp


def build_xtal_receptor(sup, force: bool) -> Path:
    """1HCK's protein alone, carried into the AF3 model frame."""
    out = PREPARED / "CDK2xtal_apo.pdb"
    if out.exists() and not force:
        print(f"reusing {out.name}")
        return out
    st = gemmi.read_structure(str(XTAL))
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_ligands_and_waters()      # ATP, Mg2+ and waters all go
    st.remove_hydrogens()
    for chain in st[0]:
        for res in chain:
            for atom in res:
                v = sup.transform.apply(atom.pos)
                atom.pos = gemmi.Position(v.x, v.y, v.z)
                atom.altloc = "\0"
                atom.occ = 1.0
    st.setup_entities()
    st.write_pdb(str(out))
    print(f"wrote {out.name}")
    return out


def sidechain_deviation(sup, pocket, xprot, mprot) -> pd.DataFrame:
    """Crystal vs model, atom by atom, in the pocket-CA frame.

    The headline CA RMSD is a *backbone* number. Vina's scoring is far more
    sensitive to where the side chains sit, so they are reported separately
    rather than averaged into one figure that hides them.
    """
    rows = []
    for num in pocket:
        for ax in xprot[num]:
            if ax.element == gemmi.Element("H"):
                continue
            am = next((a for a in mprot[num] if a.name == ax.name), None)
            if am is None:
                continue
            v = sup.transform.apply(ax.pos)
            d = float(np.linalg.norm(np.array([v.x - am.pos.x, v.y - am.pos.y,
                                               v.z - am.pos.z])))
            rows.append({"residue": f"{xprot[num].name}{num}", "resnum": num,
                         "atom": ax.name,
                         "part": "backbone" if ax.name in ("N", "CA", "C", "O")
                                 else "sidechain",
                         "deviation": round(d, 2)})
    return pd.DataFrame(rows)


def prepare(tag: str, pdb: Path, ref_sdf: Path, padding: int, force: bool):
    """Meeko receptor + ligand PDBQT. Same recipe as prepare_receptors.py."""
    rec = PREPARED / f"{tag}.pdbqt"
    if not rec.exists() or force:
        subprocess.run(["mk_prepare_receptor.py", "--read_pdb", pdb.name,
                        "-o", tag, "-p", "-v",
                        "--box_enveloping", ref_sdf.name,
                        "--padding", str(padding)],
                       cwd=PREPARED, check=True, capture_output=True, text=True)
        print(f"prepared {rec.name}")
    lig = PREPARED / f"{ref_sdf.stem}.pdbqt"
    if not lig.exists() or force:
        subprocess.run(["mk_prepare_ligand.py", "-i", ref_sdf.name,
                        "-o", lig.name],
                       cwd=PREPARED, check=True, capture_output=True, text=True)
        print(f"prepared {lig.name}")


def dock(arm: str, receptor: str, ligand: str, box: str, exh: int, modes: int,
         vina: str, force: bool) -> Path:
    """One dock, always `--cpu 1` so the seed reproduces on any machine."""
    out = PREPARED / f"{arm}.pdbqt"
    if out.exists() and not force:
        print(f"reusing {out.name}")
        return out
    cmd = [vina, "--receptor", f"{receptor}.pdbqt",
           "--ligand", f"{ligand}_ATP_ref.pdbqt", "--config", box,
           "--exhaustiveness", str(exh), "--num_modes", str(modes),
           "--seed", "42", "--cpu", "1", "--out", out.name]
    print(f"docking {arm} (exhaustiveness {exh}, {box})")
    proc = subprocess.run(cmd, cwd=PREPARED, capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"vina failed\n{proc.stdout}\n{proc.stderr}")
    return out


def crystal_atp(sup) -> Chem.Mol:
    """1HCK's ATP in the model frame - the ground-truth reference."""
    _, _, xatp = load_struct(XTAL)
    sel = gemmi.Structure()
    sel.add_model(gemmi.Model("1"))
    ch = gemmi.Chain("A")
    ch.add_residue(xatp)
    sel[0].add_chain(ch)
    sel.setup_entities()
    mol = Chem.MolFromPDBBlock(sel.make_pdb_string(), sanitize=False,
                               removeHs=False)
    mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(ATP_FLAT), mol)
    Chem.SanitizeMol(mol)
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        v = sup.transform.apply(gemmi.Position(p.x, p.y, p.z))
        conf.SetAtomPosition(i, (v.x, v.y, v.z))
    return Chem.RemoveAllHs(mol)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--vina", default=shutil.which("vina"),
                    help="path to the Vina 1.2.5 binary")
    ap.add_argument("--force", action="store_true",
                    help="redo preparation and docking even if files exist")
    args = ap.parse_args()
    if not args.vina:
        raise SystemExit("vina not on PATH - pass --vina, or use the static "
                         "binary from the AutoDock Vina releases")

    sup, pocket, xprot, mprot, _ = pocket_and_transform()
    print(f"1HCK -> AF3 model on {len(pocket)} pocket CA: "
          f"RMSD {sup.rmsd:.2f} A")
    print("pocket:", ", ".join(f"{xprot[n].name}{n}" for n in pocket), "\n")

    xtal_pdb = build_xtal_receptor(sup, args.force)

    sc = sidechain_deviation(sup, pocket, xprot, mprot)
    sc.to_csv(OUT_SC, index=False)
    per_part = sc.groupby("part").deviation.apply(
        lambda s: round(float(np.sqrt((s ** 2).mean())), 2))
    print("\npocket deviation, crystal vs model (RMS over atoms)")
    print(f"  all heavy atoms  {round(float(np.sqrt((sc.deviation ** 2).mean())), 2)} A"
          f"   ({len(sc)} atoms)")
    for part, val in per_part.items():
        print(f"  {part:15s}  {val} A")
    worst = (sc[sc.part == "sidechain"].groupby("residue").deviation
             .apply(lambda s: round(float(np.sqrt((s ** 2).mean())), 2))
             .sort_values(ascending=False).head(6))
    print("  worst side chains:",
          ", ".join(f"{r} {v}" for r, v in worst.items()))

    # receptors and ligands. The crystal receptor takes the same box file as the
    # model receptor, so the search space is identical and the receptor is the
    # only thing that changes.
    prepare("CDK2", PREPARED / "CDK2_apo.pdb",
            PREPARED / "CDK2_ATP_ref.sdf", 5, args.force)
    prepare("CDK2xtal", xtal_pdb, PREPARED / "CDK2_ATP_ref.sdf", 5, args.force)
    # padding 5, not 8, although this arm docks in the padding-8 box: the box
    # file is passed to Vina explicitly, while `-o TSSK6` also rewrites
    # TSSK6.box.txt - which is the committed padding-5 control box that
    # docking_vs_cofolding.py uses. Preparing at 8 here silently replaced it.
    prepare("TSSK6", PREPARED / "TSSK6_apo.pdb",
            PREPARED / "TSSK6_ATP_ref.sdf", 5, args.force)
    box_model = (PREPARED / "CDK2.box.txt").read_text()
    box_xtal = (PREPARED / "CDK2xtal.box.txt").read_text()
    if box_model.strip() != box_xtal.strip():
        raise SystemExit("the two CDK2 receptors did not get the same box - "
                         "the comparison would have two variables")
    print("both CDK2 receptors share one box: the receptor is the only variable")

    xref = crystal_atp(sup)
    rows = []
    for arm, receptor, ligand, box, exh, modes in ARMS:
        pdbqt = dock(arm, receptor, ligand, box, exh, modes, args.vina,
                     args.force)
        ps, scores = poses(pdbqt), vina_scores(pdbqt)
        cofold = load_sdf(PREPARED / f"{ligand}_ATP_ref.sdf")
        rec = {"arm": arm, "symbol": ligand,
               "receptor": "1HCK crystal" if "xtal" in arm else "AF3 model",
               "box": box, "exhaustiveness": exh, "modes_requested": modes,
               "ca_rmsd_pocket": round(sup.rmsd, 2), "n_pocket_ca": len(pocket)}
        summary, _ = ensemble_summary(ps, scores, cofold, prefix="co_")
        rec.update(summary)
        if ligand == "CDK2":            # only the benchmark has ground truth
            summary, _ = ensemble_summary(ps, scores, xref, prefix="xt_")
            rec.update(summary)
        rows.append(rec)

    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)

    for prefix, title in (("xt_", "against the 1HCK CRYSTAL ATP (ground truth)"),
                          ("co_", "against the CO-FOLDED ATP")):
        cols = ["arm", "receptor", "exhaustiveness",
                f"{prefix}top_rmsd_adenine", f"{prefix}best_adenine_rmsd",
                f"{prefix}best_adenine_pose", f"{prefix}adenine_ranked_first",
                f"{prefix}top_vina_score", f"{prefix}score_spread"]
        cols = [c for c in cols if c in df.columns]
        sub = df.dropna(subset=[f"{prefix}top_rmsd_adenine"])[cols]
        print(f"\n{title}")
        print(sub.to_string(index=False))

    print(f"\nwrote {OUT.relative_to(ROOT)} and {OUT_SC.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
