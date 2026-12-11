"""Stage 9: turn the co-folded AF3 models into apo receptors + reference ligands.

For each approved job, from model_0:

1. **Strip ATP and Mg2+.** The model is holo-like; leaving the ligand in defeats
   pocket detection, which is supposed to find the site without being shown it.
2. **Trim low-confidence termini** at the canonical pLDDT 70 boundary. A
   disordered tail corrupts pocket detection and inflates the docking box, and
   can drape across the ligand - which is exactly what happened to CDK20.
3. **Extract the co-folded ATP** as a reference ligand with real bond orders,
   for `--box_enveloping` and for the redocking control.

The trim walks in from each terminus while the residue's mean pLDDT is < 70 and
stops at the first confident residue. Internal low-confidence loops are left
alone - cutting them would break the chain, and they are not what distorts a
box. The rule is applied as written, with no per-target tuning; what it removes
is reported per job.

**Trimming can remove a residue that touches the ligand, and that is the point.**
CDK20's disordered C-terminal tail reaches to 2.7 A of ATP, so it was counted in
the QC pocket pLDDT and is the reason that job read 79.8, borderline. The script
therefore recomputes pocket pLDDT before and after the trim, and prints every
trimmed residue within 4.5 A of ATP rather than dropping it silently.

Reference ligand: bond orders come from the CCD ATP connectivity (flat SMILES,
bond orders only); **stereochemistry is read off the AF3 coordinates** with
AssignStereochemistryFrom3D, not taken from the template, and then checked
against the CCD stereo descriptor. All five models pass that check, so the
co-folded sugar is beta-D-ribose in every case.

Outputs: data/prepared/<SYMBOL>_apo.pdb
         data/prepared/<SYMBOL>_ATP_ref.sdf
         results/receptor_prep.csv
"""
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
JOBS = ROOT / "results/af3_jobs_biology.csv"
MODELS = ROOT / "data/af3_models"
PREPARED = ROOT / "data/prepared"
OUT = ROOT / "results/receptor_prep.csv"

PLDDT_CUT = 70.0   # AlphaFold's own "low confidence" boundary
POCKET_CUT = 4.5   # A, same as af3_qc.py

# CCD ATP connectivity, bond orders only - stereo is taken from the 3D model.
ATP_FLAT = "c1nc(c2c(n1)n(cn2)C3C(C(C(O3)COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O)O)N"
# CCD stereo descriptor (SMILES_CANONICAL, CACTVS), used only as a check. Its
# [P@]/[P@@] tags are spurious - a phosphate with two OH and one =O is not a
# stereocentre - so phosphorus chirality is stripped before comparing.
ATP_CCD = ("Nc1ncnc2n(cnc12)[C@@H]3O[C@H](CO[P@](O)(=O)O[P@@](O)(=O)O[P](O)(O)=O)"
           "[C@@H](O)[C@H]3O")


def job_dir(job: str) -> Path:
    return MODELS / ("fold_" + job.lower().replace("-", "_"))


def strip_p_stereo(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    for at in mol.GetAtoms():
        if at.GetSymbol() == "P":
            at.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return Chem.MolToSmiles(mol)


def split(path: Path):
    """model_0 -> (ordered protein residues, ATP residue, MG residue)."""
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    st.remove_alternative_conformations()
    prot, atp, mg = [], None, None
    for chain in st[0]:
        for res in chain:
            if res.name == "ATP":
                atp = res
            elif res.name == "MG":
                mg = res
            elif res.name == "HOH":
                continue
            else:
                info = gemmi.find_tabulated_residue(res.name)
                if info and info.is_amino_acid():
                    prot.append(res)
    if atp is None:
        raise SystemExit(f"{path.name}: no ATP to strip - wrong model?")
    return prot, atp, mg


def xyz(res) -> np.ndarray:
    return np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res])


def min_dist_to(res, target_xyz: np.ndarray) -> float:
    a = xyz(res)
    return float(np.sqrt(((a[:, None, :] - target_xyz[None, :, :]) ** 2).sum(-1)).min())


def pocket_plddt(residues, atp_xyz: np.ndarray) -> tuple[float, int]:
    """Mean pLDDT of protein atoms within POCKET_CUT of ATP, as af3_qc.py does."""
    vals = []
    for res in residues:
        a = xyz(res)
        d = np.sqrt(((a[:, None, :] - atp_xyz[None, :, :]) ** 2).sum(-1)).min(axis=1)
        vals.extend([at.b_iso for at, keep in zip(res, d <= POCKET_CUT) if keep])
    return (float(np.mean(vals)) if vals else np.nan), len(vals)


def trim_span(residues) -> tuple[int, int]:
    """How many residues to drop from each end: walk in while mean pLDDT < cut."""
    mean = [float(np.mean([a.b_iso for a in r])) for r in residues]
    n = 0
    while n < len(mean) and mean[n] < PLDDT_CUT:
        n += 1
    c = 0
    while c < len(mean) - n and mean[len(mean) - 1 - c] < PLDDT_CUT:
        c += 1
    return n, c


def write_apo(residues, path: Path) -> None:
    st = gemmi.Structure()
    st.add_model(gemmi.Model("1"))
    chain = gemmi.Chain("A")
    for res in residues:
        chain.add_residue(res)
    st[0].add_chain(chain)
    st.setup_entities()
    path.parent.mkdir(parents=True, exist_ok=True)
    st.write_pdb(str(path))


def write_ref_ligand(atp, path: Path) -> dict:
    """Co-folded ATP -> SDF with bond orders, explicit Hs, stereo from 3D."""
    st = gemmi.Structure()
    st.add_model(gemmi.Model("1"))
    chain = gemmi.Chain("A")
    chain.add_residue(atp)
    st[0].add_chain(chain)
    st.setup_entities()

    mol = Chem.MolFromPDBBlock(st.make_pdb_string(), sanitize=False, removeHs=False)
    if mol is None:
        raise SystemExit(f"{path.name}: RDKit could not read the extracted ATP")
    tmpl = Chem.MolFromSmiles(ATP_FLAT)
    # The warning here is the symmetric phosphate oxygens offering several equally
    # valid matches; any of them gives the same molecule.
    RDLogger.DisableLog("rdApp.warning")
    fixed = AllChem.AssignBondOrdersFromTemplate(tmpl, mol)
    RDLogger.EnableLog("rdApp.warning")
    Chem.SanitizeMol(fixed)
    Chem.AssignStereochemistryFrom3D(fixed)

    formula = rdMolDescriptors.CalcMolFormula(fixed)
    stereo_ok = (strip_p_stereo(Chem.MolToSmiles(Chem.RemoveHs(fixed)))
                 == strip_p_stereo(ATP_CCD))
    if formula != "C10H16N5O13P3":
        raise SystemExit(f"{path.name}: ATP came out as {formula}")

    withh = AllChem.AddHs(fixed, addCoords=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    with Chem.SDWriter(str(path)) as w:
        w.write(withh)
    return {"ref_formula": formula, "ref_stereo_matches_ccd": stereo_ok,
            "ref_n_atoms": withh.GetNumAtoms()}


def prepare(job: str, symbol: str, role: str) -> dict:
    d = job_dir(job)
    prot, atp, mg = split(d / f"{d.name}_model_0.cif")
    atp_xyz = xyz(atp)

    before, n_before = pocket_plddt(prot, atp_xyz)
    n_trim, c_trim = trim_span(prot)
    kept = prot[n_trim: len(prot) - c_trim] if c_trim else prot[n_trim:]
    dropped = prot[:n_trim] + (prot[len(prot) - c_trim:] if c_trim else [])
    after, n_after = pocket_plddt(kept, atp_xyz)

    near = [(r.seqid.num, r.name, round(min_dist_to(r, atp_xyz), 2),
             round(float(np.mean([a.b_iso for a in r])), 1))
            for r in dropped if min_dist_to(r, atp_xyz) <= POCKET_CUT]

    tag = symbol
    write_apo(kept, PREPARED / f"{tag}_apo.pdb")
    ref = write_ref_ligand(atp, PREPARED / f"{tag}_ATP_ref.sdf")

    def span(rs):
        return f"{rs[0].seqid.num}-{rs[-1].seqid.num}" if rs else None

    return {
        "job": job, "symbol": symbol, "role": role,
        "n_res_model": len(prot), "n_res_apo": len(kept),
        "apo_span": span(kept),
        "n_trim_nterm": n_trim, "trim_nterm": span(prot[:n_trim]),
        "n_trim_cterm": c_trim,
        "trim_cterm": span(prot[len(prot) - c_trim:]) if c_trim else None,
        "trim_nterm_plddt": round(float(np.mean(
            [a.b_iso for r in prot[:n_trim] for a in r])), 1) if n_trim else None,
        "trim_cterm_plddt": round(float(np.mean(
            [a.b_iso for r in prot[len(prot) - c_trim:] for a in r])), 1) if c_trim else None,
        "pocket_plddt_before": round(before, 1), "pocket_atoms_before": n_before,
        "pocket_plddt_after": round(after, 1), "pocket_atoms_after": n_after,
        "pocket_plddt_delta": round(after - before, 1),
        "n_trimmed_near_atp": len(near),
        "trimmed_near_atp": "; ".join(f"{n}{i}@{d}A/pLDDT{p}" for i, n, d, p in near) or None,
        "mg_stripped": mg is not None,
        **ref,
    }


def main():
    jobs = pd.read_csv(JOBS)
    rows = [prepare(j.job, j.Symbol, j.role) for _, j in jobs.iterrows()]
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    print(f"Trim rule: drop terminal residues with mean pLDDT < {PLDDT_CUT}, "
          "stopping at the first confident residue.\n")
    print(df[["symbol", "role", "n_res_model", "n_res_apo", "apo_span",
              "trim_nterm", "trim_nterm_plddt", "trim_cterm", "trim_cterm_plddt"]]
          .to_string(index=False))
    print("\npocket pLDDT, before and after the trim (bar is 80)")
    print(df[["symbol", "pocket_plddt_before", "pocket_atoms_before",
              "pocket_plddt_after", "pocket_atoms_after", "pocket_plddt_delta"]]
          .to_string(index=False))

    flagged = df[df.n_trimmed_near_atp > 0]
    if len(flagged):
        print(f"\nTrimmed residues within {POCKET_CUT} A of ATP - removed on purpose,")
        print("but they were inflating the QC pocket pLDDT, so say so in the methods:")
        for _, r in flagged.iterrows():
            print(f"  {r.symbol:8s} {r.trimmed_near_atp}")
    else:
        print(f"\nNo trimmed residue came within {POCKET_CUT} A of ATP.")

    bad = df[~df.ref_stereo_matches_ccd]
    print("\nreference ligands")
    print(f"  all formula C10H16N5O13P3, {df.ref_n_atoms.iloc[0]} atoms with Hs")
    print("  stereo vs CCD: " + ("all five match"
                                 if not len(bad) else f"MISMATCH {list(bad.symbol)}"))
    print(f"\nWrote {2 * len(df)} files to {PREPARED}")
    print(f"Saved {OUT}")


if __name__ == "__main__":
    main()
