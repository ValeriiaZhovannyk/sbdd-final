"""Compare the Boltz-2 co-folded complexes with the Vina screen poses.

Pipeline stage: reads the 107 Boltz-2 predictions for the top 1% of the TSSK6
screen and the matching Vina poses, and writes
`results/boltz_vina_comparison.csv`.

**This is a method comparison, not a validation.** TSSK6 has no experimental
structure, so neither method has ground truth here and nothing in this file
says which one is right. Two methods agreeing and two methods failing the same
way look identical from the inside. Exactly the framing `docking_vs_cofolding.py`
uses for the same reason - see that script's header and the CDK2 control, which
is the only place in this project where a crystal settles the question.

What the comparison can honestly report is three separable things, which come
apart in the data and so are kept in separate columns:

1. **Does Boltz put the ligand in the same place?** `centroid_distance`,
   `pocket_jaccard` and the RMSD columns. Spatial agreement.
2. **Does Boltz rank the compounds the way Vina does?** Correlate
   `affinity_pred_value` against `vina_score` afterwards. Ranking agreement,
   which is a different question and has a different answer.
3. **Does the Boltz pose make the hinge contacts the library was sold for?**
   `hinge_*`. Enamine pre-selected this library for hinge binding, so a pose
   that misses the hinge is a pose to distrust whatever either score says.

Conventions carried over from the rest of the project:

- **In-place RMSD, never `GetBestRMS`**, via `ligand_rmsd.rmsd_in_place`, so
  these numbers are comparable to every other RMSD in the repo. The aligned
  value is reported alongside because the gap is diagnostic: large in-place with
  small aligned means the conformer is right and the placement wrong.
- **Both the top-scored and the best-of-three Vina pose** are measured against
  Boltz. The CDK2 control showed Vina's search finding the right answer while
  its scoring function failed to rank it first, so "is Boltz's pose anywhere in
  Vina's ensemble" is the more informative question. Note the screen ran at
  `--num_modes 3`, not the 9 of the control, so the ensemble is shallower.
- **Boltz numbering is UniProt numbering**, asserted residue by residue rather
  than trusted. Boltz was given full-length TSSK6 (1-273) while Vina docked into
  the trimmed apo receptor (2-267), so the superposition runs over the shared
  residues and the extra termini are simply absent from the fit. Those termini
  are the low-pLDDT tails `prepare_receptors.py` trimmed.
- **Two superposition frames, with the ligand measured in the pocket frame.**
  `validate_cdk2_1hck.py` sets this convention: a global fit answers "is the
  model usable", a pocket fit answers "is the binding mode right", and quoting
  the global number for a ligand lets a shifted loop elsewhere leak into a
  figure meant to be about the pose. The pocket is the residues within 4.5 A of
  the co-folded ATP - defined once, not per compound, and the same cut
  `af3_qc.py` and `seed_consistency.py` use. It matters here: two of the 107
  Boltz models sit over 7 A out globally, one of them a top affinity hit.
- **The 4.0 A pocket cutoff** for `pocket_jaccard` matches the earlier notebook
  analysis so those numbers stay comparable - and reproduces them exactly, from
  an independent implementation; the 3.5 A hinge cutoff matches `af3_qc.py`.

Caveat this script records rather than fixes: 35 of the 107 compounds have an
unassigned stereocentre in the vendor record, and the Boltz input SMILES carry
the *same* arbitrary configuration RDKit chose for docking. `--use_potentials`
does not help - its chirality potential enforces the configuration given in the
input, so it held that choice in place rather than resolving it. The
`stereo_arbitrary` column flags them; they need a `--stereo all` re-dock before
any one of them is nameable.
"""
from pathlib import Path
import json
import sys

import gemmi
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ligand_rmsd import poses, rmsd_in_place  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ROOT = next(p for p in [Path.cwd(), *Path.cwd().parents]
            if (p / "pyproject.toml").is_file())

BOLTZ = ROOT / "results/boltz_analysis/boltz_analysis"
PRED = BOLTZ / "batch_results_potentials/boltz_results_inputs/predictions"
SCREEN = ROOT / "results/screen_TSSK6_results"
APO = ROOT / "data/prepared/TSSK6_apo.pdb"
ATP_REF = ROOT / "data/prepared/TSSK6_ATP_ref.sdf"
OUT = ROOT / "results/boltz_vina_comparison.csv"

POCKET_CUT = 4.0    # A, matches the earlier notebook pocket analysis
FRAME_CUT = 4.5     # A, the co-folded-ATP pocket cut used everywhere else
HINGE_CUT = 3.5     # A, matches af3_qc.py
# TSSK6 hinge, from the table in CLAUDE.md: Ala93 NH donates to the adenine N1
# position, Glu91 backbone C=O accepts from the N6 position.
HINGE_DONOR = (93, "N")
HINGE_ACCEPTOR = (91, "O")


def is_aa(res) -> bool:
    info = gemmi.find_tabulated_residue(res.name)
    return info is not None and info.is_amino_acid()


def protein_ca(chain) -> dict[int, tuple[str, np.ndarray]]:
    out = {}
    for res in chain:
        if not is_aa(res):
            continue
        ca = res.find_atom("CA", "*")
        if ca is not None:
            out[res.seqid.num] = (res.name, np.array(ca.pos.tolist()))
    return out


def kabsch(mobile: np.ndarray, fixed: np.ndarray):
    """Rotation and translation carrying `mobile` onto `fixed`, plus the RMSD."""
    mc, fc = mobile.mean(0), fixed.mean(0)
    cov = (mobile - mc).T @ (fixed - fc)
    v, _, wt = np.linalg.svd(cov)
    d = np.sign(np.linalg.det(v @ wt))
    rot = v @ np.diag([1.0, 1.0, d]) @ wt
    moved = (mobile - mc) @ rot + fc
    rmsd = float(np.sqrt(((moved - fixed) ** 2).sum(-1).mean()))
    return rot, mc, fc, rmsd


def boltz_ligand_mol(residue, smiles: str) -> Chem.Mol:
    """The co-folded ligand as an RDKit molecule with correct bond orders.

    The CIF carries elements and coordinates but no bond orders, so
    connectivity is determined from the geometry and the orders come from the
    SMILES that was handed to Boltz - the same `AssignBondOrdersFromTemplate`
    route `prepare_receptors.py` uses for the reference ATP. The SMILES is the
    one recorded in `ligand_mapping.csv`, so the molecule measured here is
    exactly the molecule predicted.

    Coordinates go through XYZ rather than a hand-built PDB block: PDB is
    fixed-column, an off-by-one in the residue-name field silently yields a
    molecule with zero atoms, and nothing downstream notices until the
    substructure match fails.

    Hydrogen counts and formal charges are copied back from the template atom
    by atom. An XYZ-derived molecule has every atom flagged `NoImplicit` with
    no explicit hydrogens, which leaves an aromatic `[nH]` without its hydrogen
    and makes the ring unkekulizable. The caller checks the canonical SMILES
    afterwards, so a bad transfer cannot pass silently.
    """
    atoms = [a for a in residue if a.element.name != "H"]
    xyz = f"{len(atoms)}\n\n" + "\n".join(
        f"{a.element.name} {a.pos.x:.4f} {a.pos.y:.4f} {a.pos.z:.4f}"
        for a in atoms)
    raw = Chem.MolFromXYZBlock(xyz)
    if raw is None:
        raise ValueError("could not read ligand coordinates from the CIF")
    rdDetermineBonds.DetermineConnectivity(raw)

    template = Chem.MolFromSmiles(smiles)
    if template is None:
        raise ValueError("could not parse the recorded SMILES")
    mol = AllChem.AssignBondOrdersFromTemplate(template, raw)

    match = mol.GetSubstructMatch(template)
    if not match:
        raise ValueError("bond orders assigned but the template no longer matches")
    rw = Chem.RWMol(mol)
    for ti, mi in enumerate(match):
        src, dst = template.GetAtomWithIdx(ti), rw.GetAtomWithIdx(mi)
        dst.SetNumExplicitHs(src.GetTotalNumHs())
        dst.SetNoImplicit(True)
        dst.SetNumRadicalElectrons(0)
        dst.SetFormalCharge(src.GetFormalCharge())
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)

    # Read the configuration back off the predicted coordinates, so the caller
    # can check what Boltz actually built against what it was told to build.
    Chem.AssignStereochemistryFrom3D(mol)
    return mol


def transform(mol: Chem.Mol, rot, mc, fc) -> Chem.Mol:
    """Copy of `mol` with its conformer carried into the receptor frame."""
    out = Chem.Mol(mol)
    conf = out.GetConformer()
    moved = (conf.GetPositions() - mc) @ rot + fc
    for i, xyz in enumerate(moved):
        conf.SetAtomPosition(i, xyz.tolist())
    return out


def pocket_residues(chain, lig_coords: np.ndarray, cut: float) -> set[int]:
    hit = set()
    for res in chain:
        if not is_aa(res):
            continue
        xyz = np.array([a.pos.tolist() for a in res if a.element.name != "H"])
        if len(xyz) == 0:
            continue
        d = np.linalg.norm(xyz[:, None, :] - lig_coords[None, :, :], axis=-1)
        if d.min() <= cut:
            hit.add(res.seqid.num)
    return hit


def hinge_contacts(chain, mol: Chem.Mol) -> dict:
    """Shortest hinge donor/acceptor distances in the Boltz complex.

    Measured inside the Boltz structure, so it needs no superposition. Only N
    and O ligand atoms count, which is the same crude polar-partner test
    `af3_qc.py` applies to the adenine positions.
    """
    conf = mol.GetConformer().GetPositions()
    polar = np.array([conf[a.GetIdx()] for a in mol.GetAtoms()
                      if a.GetSymbol() in ("N", "O")])
    out = {}
    for label, (num, name) in (("ala93_nh", HINGE_DONOR),
                               ("glu91_co", HINGE_ACCEPTOR)):
        res = next((r for r in chain if r.seqid.num == num), None)
        atom = res.find_atom(name, "*") if res is not None else None
        if atom is None or len(polar) == 0:
            out[f"hinge_{label}_dist"] = np.nan
            out[f"hinge_{label}"] = False
            continue
        d = float(np.linalg.norm(polar - np.array(atom.pos.tolist()),
                                 axis=-1).min())
        out[f"hinge_{label}_dist"] = round(d, 2)
        out[f"hinge_{label}"] = bool(d <= HINGE_CUT)
    out["hinge_pair"] = bool(out["hinge_ala93_nh"] and out["hinge_glu91_co"])
    return out


def main() -> None:
    mapping = pd.read_csv(BOLTZ / "ligand_mapping.csv")
    prep = pd.read_csv(ROOT / "results/ligand_library_prep.csv").set_index(
        "catalog_id")

    apo = gemmi.read_structure(str(APO))
    apo.setup_entities()
    apo_chain = apo[0]["A"]
    apo_ca = protein_ca(apo_chain)

    # Pocket frame. Defined once from the co-folded ATP at the same 4.5 A cut
    # af3_qc.py, seed_consistency.py and validate_cdk2_1hck.py use, so it is the
    # same pocket throughout the project and does not move with the compound.
    atp = Chem.MolFromMolFile(str(ATP_REF), removeHs=False)
    if atp is None:
        raise SystemExit(f"could not read the reference ATP at {ATP_REF}")
    frame_res = sorted(pocket_residues(
        apo_chain, atp.GetConformer().GetPositions(), FRAME_CUT) & set(apo_ca))
    print(f"apo receptor: {len(apo_ca)} CA, "
          f"{min(apo_ca)}-{max(apo_ca)} (Vina frame)")
    print(f"pocket frame: {len(frame_res)} CA within {FRAME_CUT} A of the "
          f"co-folded ATP\n")

    rows = []
    for row in mapping.itertuples(index=False):
        rec = {"boltz_id": row.boltz_id, "catalog_id": row.catalog_id,
               "vina_rank": row.vina_rank, "vina_score": row.best_score,
               "n_heavy_atoms": row.n_heavy_atoms}

        n_unassigned = int(prep.at[row.catalog_id, "n_unassigned"])
        rec["n_unassigned"] = n_unassigned
        rec["stereo_arbitrary"] = n_unassigned > 0

        aff = json.loads((PRED / row.boltz_id /
                          f"affinity_{row.boltz_id}.json").read_text())
        conf = json.loads((PRED / row.boltz_id /
                           f"confidence_{row.boltz_id}_model_0.json").read_text())
        rec.update(
            affinity_pred_value=aff["affinity_pred_value"],
            affinity_probability_binary=aff["affinity_probability_binary"],
            pose_passed_checks=aff["affinity_pose_passed_checks"],
            # Boltz-2 reports log10(IC50 / uM), so pIC50 = 6 - value.
            boltz_pic50=round(6.0 - aff["affinity_pred_value"], 3),
            confidence_score=conf["confidence_score"],
            ligand_iptm=conf["ligand_iptm"],
            complex_plddt=conf["complex_plddt"],
        )

        # Ligand efficiency, kcal/mol per heavy atom. Boltz affinity correlates
        # with ligand size, so the raw value flatters the biggest compounds.
        rec["le_vina"] = round(-row.best_score / row.n_heavy_atoms, 3)
        rec["le_boltz"] = round(
            1.37 * rec["boltz_pic50"] / row.n_heavy_atoms, 3)

        try:
            st = gemmi.read_structure(
                str(PRED / row.boltz_id / f"{row.boltz_id}_model_0.cif"))
            st.setup_entities()
            bz_chain, bz_lig = st[0]["A"], st[0]["B"][0]

            bz_ca = protein_ca(bz_chain)
            shared = sorted(set(apo_ca) & set(bz_ca))
            mismatch = [n for n in shared if apo_ca[n][0] != bz_ca[n][0]]
            if mismatch:
                raise ValueError(
                    f"residue identity differs at {mismatch[:5]} - the "
                    "numbering assumption is wrong, not just the geometry")
            _, _, _, ca_global = kabsch(
                np.array([bz_ca[n][1] for n in shared]),
                np.array([apo_ca[n][1] for n in shared]))
            pocket_shared = [n for n in frame_res if n in bz_ca]
            rot, mc, fc, ca_pocket = kabsch(
                np.array([bz_ca[n][1] for n in pocket_shared]),
                np.array([apo_ca[n][1] for n in pocket_shared]))
            rec["n_ca_aligned"] = len(shared)
            rec["n_ca_pocket"] = len(pocket_shared)
            rec["ca_rmsd_global"] = round(ca_global, 2)
            rec["ca_rmsd_pocket"] = round(ca_pocket, 2)

            bz_mol = boltz_ligand_mol(bz_lig, row.smiles)
            # Does the predicted complex carry the configuration Boltz was
            # given? `--use_potentials` enables a chirality potential that
            # enforces the input configuration rather than resolving an
            # undefined one, and the input SMILES specify every centre - so
            # this is expected to be True everywhere, including for the 35
            # compounds whose configuration was an arbitrary choice at prep
            # time. It is checked rather than assumed because the whole
            # stereochemistry caveat rests on it.
            rec["stereo_matches_input"] = (
                Chem.MolToSmiles(bz_mol) == Chem.CanonSmiles(row.smiles))
            rec.update(hinge_contacts(bz_chain, bz_mol))

            bz_in_vina_frame = transform(bz_mol, rot, mc, fc)
            ref_xyz = bz_in_vina_frame.GetConformer().GetPositions()

            vina_poses = poses(SCREEN / "poses" / f"{row.catalog_id}.pdbqt")
            measured = [rmsd_in_place(p, bz_in_vina_frame, parts={})
                        for p in vina_poses]
            best = int(np.argmin([m["rmsd"] for m in measured]))
            rec.update(
                n_vina_modes=len(vina_poses),
                rmsd_top=measured[0]["rmsd"],
                rmsd_top_aligned=measured[0]["rmsd_aligned"],
                rmsd_best=measured[best]["rmsd"],
                best_mode=best + 1,
                rmsd_per_mode=" ".join(f"{m['rmsd']:.2f}" for m in measured),
            )

            top_xyz = vina_poses[0].GetConformer().GetPositions()
            rec["centroid_distance"] = round(
                float(np.linalg.norm(top_xyz.mean(0) - ref_xyz.mean(0))), 2)

            vina_pocket = pocket_residues(apo_chain, top_xyz, POCKET_CUT)
            boltz_pocket = pocket_residues(
                bz_chain,
                bz_mol.GetConformer().GetPositions(), POCKET_CUT) & set(apo_ca)
            union = vina_pocket | boltz_pocket
            rec.update(
                vina_pocket_size=len(vina_pocket),
                boltz_pocket_size=len(boltz_pocket),
                common_residues=len(vina_pocket & boltz_pocket),
                pocket_jaccard=round(
                    len(vina_pocket & boltz_pocket) / len(union), 3)
                if union else np.nan,
            )
            rec["status"] = "ok"

        except Exception as exc:                       # noqa: BLE001
            rec["status"] = "failed"
            rec["error"] = str(exc)
            print(f"  {row.boltz_id} ({row.catalog_id}) failed: {exc}")

        rows.append(rec)

    df = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, index=False)

    ok = df[df.status == "ok"]
    print(f"\n{len(ok)}/{len(df)} compared, written to "
          f"{OUT.relative_to(ROOT)}\n")
    if ok.empty:
        return

    print(f"Superposition  global ({int(ok.n_ca_aligned.median())} CA)  "
          f"{ok.ca_rmsd_global.min():.2f}-{ok.ca_rmsd_global.max():.2f} A "
          f"(median {ok.ca_rmsd_global.median():.2f})")
    print(f"               pocket ({int(ok.n_ca_pocket.median())} CA)  "
          f"{ok.ca_rmsd_pocket.min():.2f}-{ok.ca_rmsd_pocket.max():.2f} A "
          f"(median {ok.ca_rmsd_pocket.median():.2f})  <- ligand measured here")
    for col, unit in (("rmsd_top", "A"), ("rmsd_best", "A"),
                      ("centroid_distance", "A"), ("pocket_jaccard", "")):
        print(f"{col:>14s} {'':14s}"
              f"{ok[col].min():.2f}-{ok[col].max():.2f} {unit} "
              f"(median {ok[col].median():.2f})")

    print(f"\nHinge, Boltz pose   Ala93 NH  {int(ok.hinge_ala93_nh.sum())}/{len(ok)}"
          f"   Glu91 C=O {int(ok.hinge_glu91_co.sum())}/{len(ok)}"
          f"   both {int(ok.hinge_pair.sum())}/{len(ok)}")
    print(f"Arbitrary stereocentre  {int(df.stereo_arbitrary.sum())}/{len(df)} "
          "- not nameable until a --stereo all re-dock")
    print(f"Boltz pose carries the input configuration  "
          f"{int(ok.stereo_matches_input.sum())}/{len(ok)} "
          "- it enforced the choice, it did not resolve it")

    from scipy.stats import spearmanr
    print("\nRanking agreement (Spearman, within the top 1% only - the Vina "
          f"scores span just {ok.vina_score.max() - ok.vina_score.min():.2f} "
          "kcal/mol,\nwhich is inside Vina's own error, so this is a "
          "range-restricted correlation):")
    for a, b in (("vina_score", "affinity_pred_value"),
                 ("vina_score", "affinity_probability_binary"),
                 ("vina_score", "ligand_iptm"),
                 ("le_vina", "le_boltz"),
                 ("n_heavy_atoms", "affinity_pred_value"),
                 ("rmsd_top", "affinity_pred_value")):
        rho, p = spearmanr(ok[a], ok[b])
        print(f"  {a:>14s} vs {b:<28s} rho={rho:+.3f}  p={p:.3g}")


if __name__ == "__main__":
    main()
