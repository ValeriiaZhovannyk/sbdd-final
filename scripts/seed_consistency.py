"""How reproducible is the co-folded ATP pose across AF3 seeds?

`af3_qc.py` judged one model per job (`model_0`), and `model_0` then went on to
do two load-bearing jobs: it is the reference the whole docking-vs-co-folding
comparison is measured against, and via `--box_enveloping` it defines every
docking box. Both therefore rest on a single seed unless this is checked.

`validate_cdk2_1hck.py` already answered it for the benchmark, against the
crystal: ATP RMSD 0.39 / 0.40 / 0.47 / 0.40 / 0.40 A for `model_0..4`. The four
unsolved targets have no crystal, so the question has to be asked differently -
not "is each seed right" but **"do the seeds agree with each other"**. A tight
spread does not prove the pose is correct (all five could be wrong the same
way, exactly as with method agreement in `docking_vs_cofolding.py`); it only
removes the worry that `model_0` was a lucky or unlucky draw.

Each seed is superposed onto `model_0` on the **pocket CA atoms** - residues
within 4.5 A of `model_0`'s ATP, the same cut used in `af3_qc.py`,
`prepare_receptors.py` and the docking scripts - and its ATP is carried into
`model_0`'s frame by that transform. Measuring in the pocket frame rather than
globally keeps a shifted activation loop or a floppy terminus out of a number
that is meant to be about the ligand; the construct is identical across seeds,
so residues map one to one and the script asserts that rather than aligning.

RMSD is then measured with `ligand_rmsd.rmsd_in_place`, so these numbers are
directly comparable to every other RMSD in the project and inherit the
phosphate-oxygen symmetry handling. Read adenine first: the triphosphate is
solvent-exposed and chelates the Mg2+, so it moves first and inflates the
whole-molecule number even when the recognition element is seated.

Output: results/seed_consistency.csv
"""
import sys
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ligand_rmsd import rmsd_in_place

ROOT = Path(__file__).resolve().parents[1]
MODELS = ROOT / "data/af3_models"
JOBS = ROOT / "results/af3_jobs_biology.csv"
OUT = ROOT / "results/seed_consistency.csv"

N_SEEDS = 5
POCKET_CUT = 4.5
ATP_FLAT = "c1nc(c2c(n1)n(cn2)C3C(C(C(O3)COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O)O)N"


def job_dir(job: str) -> Path:
    return MODELS / ("fold_" + job.lower().replace("-", "_"))


def split(path: Path):
    """CIF -> ({seqid: protein residue}, ATP residue)."""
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
    if atp is None:
        raise SystemExit(f"{path.name}: no ATP found")
    return prot, atp


def atp_mol(atp) -> Chem.Mol:
    """Co-folded ATP residue -> RDKit mol with bond orders, heavy atoms only."""
    st = gemmi.Structure()
    st.add_model(gemmi.Model("1"))
    ch = gemmi.Chain("A")
    ch.add_residue(atp)
    st[0].add_chain(ch)
    st.setup_entities()
    mol = Chem.MolFromPDBBlock(st.make_pdb_string(), sanitize=False, removeHs=False)
    # The warning is the symmetric phosphate oxygens offering several equally
    # valid matches; any of them gives the same molecule.
    RDLogger.DisableLog("rdApp.warning")
    mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(ATP_FLAT), mol)
    RDLogger.EnableLog("rdApp.warning")
    Chem.SanitizeMol(mol)
    return Chem.RemoveAllHs(mol)


def transformed(mol: Chem.Mol, tr) -> Chem.Mol:
    out = Chem.Mol(mol)
    conf = out.GetConformer()
    for i in range(out.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        v = tr.apply(gemmi.Position(p.x, p.y, p.z))
        conf.SetAtomPosition(i, (v.x, v.y, v.z))
    return out


def pocket_residues(prot: dict, atp) -> list[int]:
    axyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atp])
    keep = []
    for num, res in prot.items():
        rxyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res])
        d = np.sqrt(((rxyz[:, None, :] - axyz[None, :, :]) ** 2).sum(-1)).min()
        if d <= POCKET_CUT:
            keep.append(num)
    return sorted(keep)


def one_job(job: str, symbol: str, role: str) -> list[dict]:
    d = job_dir(job)
    ref_prot, ref_atp_res = split(d / f"{d.name}_model_0.cif")
    ref_atp = atp_mol(ref_atp_res)
    pocket = pocket_residues(ref_prot, ref_atp_res)

    rows = []
    for seed in range(N_SEEDS):
        cif = d / f"{d.name}_model_{seed}.cif"
        if not cif.exists():
            print(f"  {symbol}: model_{seed} missing, skipped")
            continue
        prot, atp_res = split(cif)

        # identical construct across seeds, so numbering must map one to one
        bad = [n for n in pocket
               if n not in prot or prot[n].name != ref_prot[n].name]
        if bad:
            raise SystemExit(f"{symbol} model_{seed}: pocket residues differ "
                             f"at {bad[:5]} - seeds are not the same construct")

        if seed == 0:
            ca_rmsd, mol = 0.0, ref_atp
        else:
            sup = gemmi.superpose_positions(
                [ref_prot[n]["CA"][0].pos for n in pocket],
                [prot[n]["CA"][0].pos for n in pocket])
            ca_rmsd = sup.rmsd
            mol = transformed(atp_mol(atp_res), sup.transform)

        r = rmsd_in_place(mol, ref_atp)
        rows.append({"symbol": symbol, "role": role, "job": job, "seed": seed,
                     "n_pocket_ca": len(pocket),
                     "ca_rmsd_pocket": round(ca_rmsd, 2), **r})
    return rows


def main():
    jobs = pd.read_csv(JOBS)
    print(f"Seed consistency of the co-folded ATP pose, {N_SEEDS} seeds per job.")
    print("model_0 is the reference; each seed is superposed on pocket CA atoms "
          "and\nits ATP carried into model_0's frame. Agreement, not accuracy.\n")

    rows = []
    for _, j in jobs.iterrows():
        print(f"{j.Symbol}:")
        rows += one_job(j.job, j.Symbol, j.role)
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    print("\nPer seed, ATP vs model_0 in the pocket frame (A, in place)")
    print(df[["symbol", "seed", "ca_rmsd_pocket", "rmsd", "rmsd_adenine",
              "rmsd_ribose", "rmsd_phosphate"]].to_string(index=False))

    # seed 0 is the reference and is trivially 0.0, so it is excluded
    nz = df[df.seed != 0]
    agg = nz.groupby("symbol").agg(
        n=("seed", "count"),
        adenine_max=("rmsd_adenine", "max"),
        adenine_mean=("rmsd_adenine", "mean"),
        whole_max=("rmsd", "max"),
        phosphate_max=("rmsd_phosphate", "max"),
        ca_max=("ca_rmsd_pocket", "max")).round(2)
    print("\nSpread across seeds 1-4 (seed 0 is the reference, excluded)")
    print(agg.to_string())

    worst = nz.loc[nz.rmsd_adenine.idxmax()]
    print(f"\nWorst adenine disagreement anywhere: {worst.symbol} model_"
          f"{int(worst.seed)} at {worst.rmsd_adenine} A")
    print("Bar: adenine within ~1 A across seeds means model_0 is not a lucky "
          "draw and\nthe box and the comparison reference are both safe to "
          "stand on.")
    print(f"\nSaved {OUT}")


if __name__ == "__main__":
    main()
