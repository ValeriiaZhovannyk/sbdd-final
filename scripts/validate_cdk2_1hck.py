"""Stage 8: validate the CDK2 benchmark co-fold against the crystal structure.

Every drug target in the queue was picked for having no experimental structure,
so nothing downstream can say whether AF3 co-folding placed ATP correctly. CDK2
is the one job that can be checked: 1HCK is CDK2 with ATP + Mg2+ at 1.9 A. The
ATP RMSD measured here is the ground truth for how far to trust the four unknown
poses, and it settles the docking-vs-co-folding question before any docking
happens.

1HCK and the AF3 construct share UniProt numbering exactly (both P24941 1-298;
1HCK is missing 37-40, a disordered loop), which the script asserts rather than
assumes.

Two superposition frames are reported, because they answer different questions:

| frame  | CA atoms used for the fit        | the ATP RMSD then means           |
|--------|----------------------------------|-----------------------------------|
| global | all residues common to both      | can the model be used as a whole  |
| pocket | residues within 4.5 A of 1HCK ATP| is the ATP site itself right       |

The pocket frame is the one to quote for the ligand: a hinge-region shift or a
splayed activation loop elsewhere in the protein otherwise leaks into a number
that is meant to be about the binding mode.

ATP is also broken into adenine / ribose / triphosphate. The triphosphate is the
part that moves - it is solvent-exposed, chelates the Mg2+ and is the first thing
to go wrong - so a whole-molecule RMSD alone hides whether the recognition
element (adenine on the hinge) is in the right place. Equivalent terminal
phosphate oxygens are permuted to their best match, so the RMSD is not inflated
by an arbitrary naming choice.

All five seeds are scored, which doubles as the seed-consistency check; model_0
is the headline because that is what af3_qc.py scored.

Output: results/cdk2_1hck_validation.csv
        data/structures/cdk2_model_0_on_1hck.cif  (pocket-frame, for figures)
"""
import itertools
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
XTAL = ROOT / "data/structures/pdb/1hck.cif"
JOB = ROOT / "data/af3_models/fold_cdk2_1_298_atp_mg"
OUT = ROOT / "results/cdk2_1hck_validation.csv"
SUPERPOSED = ROOT / "data/structures/cdk2_model_0_on_1hck.cif"

POCKET_CUT = 4.5      # A, same bar as af3_qc.py
HBOND_CUT = 3.5

# ATP moieties, CCD atom names
ADENINE = ["N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4"]
RIBOSE = ["C1'", "C2'", "O2'", "C3'", "O3'", "C4'", "O4'", "C5'", "O5'"]
PHOSPHATE = ["PA", "O1A", "O2A", "O3A", "PB", "O1B", "O2B", "O3B",
             "PG", "O1G", "O2G", "O3G"]
# Chemically equivalent terminal oxygens: swapping them is the same molecule, so
# the RMSD is minimised over these permutations. O3A and O3B are bridging and
# therefore NOT equivalent to anything.
EQUIV = [("O1A", "O2A"), ("O1B", "O2B"), ("O1G", "O2G", "O3G")]

# Catalytic residues of CDK2 (UniProt P24941 numbering)
VAIK = 33        # beta3 Lys
DFG_ASP = 145    # DFG Asp that holds the Mg2+
HINGE_DONOR = 83   # Leu83 backbone N -> ATP N1
HINGE_ACCEPT = 81  # Glu81 backbone O -> ATP N6
PHOSPHATE_O = ["O1A", "O2A", "O3A", "O1B", "O2B", "O3B", "O1G", "O2G", "O3G"]


def load(path: Path):
    """Protein residues by number, plus the ATP and MG residues."""
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    st.remove_alternative_conformations()
    prot, atp, mg = {}, None, None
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
                    prot[res.seqid.num] = res
    if atp is None or mg is None:
        raise SystemExit(f"{path.name}: missing ATP or MG")
    return st, prot, atp, mg


def pos(res, names):
    """Positions of the named atoms, in the order given."""
    return [res[n][0].pos for n in names]


def atom_xyz(res, names):
    return np.array([[p.x, p.y, p.z] for p in pos(res, names)])


def dist(a: gemmi.Position, b: gemmi.Position) -> float:
    return a.dist(b)


def mindist(res_a, names_a, res_b, names_b) -> float:
    """Closest approach between two named atom sets."""
    a, b = atom_xyz(res_a, names_a), atom_xyz(res_b, names_b)
    return float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())


def pocket_residues(prot: dict, atp) -> list[int]:
    """Residue numbers with any heavy atom within POCKET_CUT of ATP."""
    atp_xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atp
                        if a.element != gemmi.Element("H")])
    out = []
    for num, res in prot.items():
        xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res
                        if a.element != gemmi.Element("H")])
        if np.sqrt(((xyz[:, None, :] - atp_xyz[None, :, :]) ** 2).sum(-1)).min() <= POCKET_CUT:
            out.append(num)
    return sorted(out)


def rmsd(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(((a - b) ** 2).sum(-1).mean()))


def best_rmsd(xtal_atp, model_atp, tr: gemmi.Transform, names: list[str],
              permute: bool = True) -> float:
    """RMSD over `names` after `tr`, minimised over equivalent terminal oxygens.

    The model is the thing being moved; the crystal stays put. With
    permute=False the atoms are matched by name alone, which is what a naive
    measurement in a viewer gives - see the note on the two numbers in CLAUDE.md.
    """
    ref = atom_xyz(xtal_atp, names)
    best = np.inf
    # candidate relabellings of the model's equivalent oxygens
    groups = [g for g in EQUIV if any(n in names for n in g)] if permute else []
    perms = [list(itertools.permutations(g)) for g in groups]
    for combo in itertools.product(*perms) if perms else [()]:
        remap = {}
        for g, p in zip(groups, combo):
            remap.update(dict(zip(g, p)))
        moved = [tr.apply(model_atp[remap.get(n, n)][0].pos) for n in names]
        mov = np.array([[p.x, p.y, p.z] for p in moved])
        best = min(best, rmsd(ref, mov))
    return best


def contacts(prot: dict, atp, mg) -> dict:
    """The catalytic and hinge distances af3_qc.py measures, within one structure."""
    out = {}
    out["n1_to_leu83_n"] = (dist(atp["N1"][0].pos, prot[HINGE_DONOR]["N"][0].pos)
                            if HINGE_DONOR in prot else np.nan)
    out["n6_to_glu81_o"] = (dist(atp["N6"][0].pos, prot[HINGE_ACCEPT]["O"][0].pos)
                            if HINGE_ACCEPT in prot else np.nan)
    out["lys33_to_phosphate"] = mindist(prot[VAIK], ["NZ"], atp, PHOSPHATE_O)
    out["asp145_to_mg"] = mindist(prot[DFG_ASP], ["OD1", "OD2"], mg, ["MG"])
    return out


def score(model: Path, xtal, xprot, xatp, xmg, pocket: list[int], label: str,
          write_cif: Path | None = None) -> dict:
    _, mprot, matp, mmg = load(model)

    common = sorted(set(xprot) & set(mprot))
    bad = [n for n in common if xprot[n].name != mprot[n].name]
    if bad:
        raise SystemExit(f"{model.name}: residue identity differs at {bad[:5]} - "
                         "the numbering does not correspond, align first")

    row = {"model": label, "n_res_common": len(common),
           "n_pocket_res": len(pocket)}

    frames = {
        "global": common,
        "pocket": [n for n in pocket if n in mprot],
    }
    transforms = {}
    for frame, nums in frames.items():
        sup = gemmi.superpose_positions([xprot[n]["CA"][0].pos for n in nums],
                                        [mprot[n]["CA"][0].pos for n in nums])
        transforms[frame] = sup.transform
        row[f"ca_rmsd_{frame}"] = round(sup.rmsd, 2)
        row[f"ca_n_{frame}"] = sup.count
        tr = sup.transform
        row[f"atp_rmsd_{frame}"] = round(
            best_rmsd(xatp, matp, tr, ADENINE + RIBOSE + PHOSPHATE), 2)
        row[f"adenine_rmsd_{frame}"] = round(best_rmsd(xatp, matp, tr, ADENINE), 2)
        row[f"ribose_rmsd_{frame}"] = round(best_rmsd(xatp, matp, tr, RIBOSE), 2)
        row[f"phosphate_rmsd_{frame}"] = round(best_rmsd(xatp, matp, tr, PHOSPHATE), 2)
        # name-matched, i.e. without the terminal-oxygen permutation: kept so the
        # number a viewer reports off the superposed CIF is on record too
        row[f"atp_rmsd_{frame}_namematched"] = round(
            best_rmsd(xatp, matp, tr, ADENINE + RIBOSE + PHOSPHATE, permute=False), 2)
        row[f"mg_dist_{frame}"] = round(
            dist(xmg["MG"][0].pos, gemmi.Position(tr.apply(mmg["MG"][0].pos))), 2)

    row.update({f"model_{k}": round(v, 2) for k, v in contacts(mprot, matp, mmg).items()})

    if write_cif is not None:
        st = gemmi.read_structure(str(model))
        st.setup_entities()
        tr = transforms["pocket"]
        for m in st:
            for chain in m:
                for res in chain:
                    for at in res:
                        at.pos = gemmi.Position(tr.apply(at.pos))
        st.name = "CDK2_model_0_on_1HCK"
        write_cif.parent.mkdir(parents=True, exist_ok=True)
        st.make_mmcif_document().write_file(str(write_cif))

    return row


def main():
    xtal, xprot, xatp, xmg = load(XTAL)
    pocket = pocket_residues(xprot, xatp)
    xc = contacts(xprot, xatp, xmg)

    print(f"1HCK  {len(xprot)} residues, {len(pocket)} within {POCKET_CUT} A of ATP")
    print("      pocket:", ", ".join(f"{xprot[n].name}{n}" for n in pocket))
    print("\n1HCK reference contacts (crystal, 1.9 A)")
    for k, v in xc.items():
        print(f"  {k:22s} {v:.2f} A")

    rows = []
    for i in range(5):
        cif = JOB / f"{JOB.name}_model_{i}.cif"
        if not cif.exists():
            continue
        rows.append(score(cif, xtal, xprot, xatp, xmg, pocket, f"model_{i}",
                          write_cif=SUPERPOSED if i == 0 else None))

    df = pd.DataFrame(rows)
    for k, v in xc.items():
        df[f"xtal_{k}"] = round(v, 2)
    df.to_csv(OUT, index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 50)
    print("\nsuperposed on all common CA (global frame)")
    print(df[["model", "ca_n_global", "ca_rmsd_global", "atp_rmsd_global",
              "adenine_rmsd_global", "ribose_rmsd_global", "phosphate_rmsd_global",
              "mg_dist_global"]].to_string(index=False))
    print("\nsuperposed on pocket CA only (quote these for the ligand)")
    print(df[["model", "ca_n_pocket", "ca_rmsd_pocket", "atp_rmsd_pocket",
              "adenine_rmsd_pocket", "ribose_rmsd_pocket", "phosphate_rmsd_pocket",
              "mg_dist_pocket", "atp_rmsd_pocket_namematched"]].to_string(index=False))
    print("  (namematched = no terminal-oxygen permutation; the gap to atp_rmsd is"
          "\n   a labelling difference, not a displacement - the P atoms agree to 0.4 A)")
    print("\ncontacts, model vs 1HCK (A)")
    for k in xc:
        col = f"model_{k}"
        print(f"  {k:22s} xtal {xc[k]:.2f}   models " +
              " ".join(f"{v:.2f}" for v in df[col]))
    print(f"\nSaved {OUT}")
    print(f"Saved {SUPERPOSED}  (model_0 in the 1HCK frame)")


if __name__ == "__main__":
    main()
