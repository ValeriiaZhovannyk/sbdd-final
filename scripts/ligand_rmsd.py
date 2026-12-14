"""Shared helper: load Vina poses and measure ligand RMSD. Not a pipeline stage.

Imported by `atp_redock_control.py` (the CDK2 benchmark, against the 1HCK
crystal) and `docking_vs_cofolding.py` (the four unknown targets, against the
co-folded pose). It lives in one place so the two cannot drift apart - they must
measure identically for their numbers to be comparable, which is the whole point
of having a control.

**Use `rmsd_in_place`, not RDKit's `GetBestRMS`.** Both are symmetry-aware, but
`GetBestRMS` *aligns* the probe onto the reference before measuring, which
deletes exactly the placement error a docking RMSD exists to report: a pose in
the wrong subsite can score well. `rmsd_aligned` is provided too, because the
gap between the two is diagnostic - large in-place RMSD with small aligned RMSD
means the conformer is right and the placement is wrong, rather than the
molecule coming out mangled.

ATP is split into adenine / ribose / triphosphate by rule rather than SMARTS,
which is exact for ATP and verified to partition all 31 heavy atoms with no
overlap (10 / 9 / 12):

- **phosphate**: every P, plus every O bonded only to P. Keeps the bridging
  O3A/O3B in; leaves O5' out, since O5' also bonds C5'.
- **adenine**: every aromatic atom, plus the exocyclic N6 on the ring.
- **ribose**: the remainder.

The split matters because the receptor PDBQT has no Mg2+, so the triphosphate
has nothing to chelate, splays into solvent and inflates whole-molecule RMSD
even when the binding mode is right. Judge adenine first.

One atom mapping is chosen per pose - the one minimising whole-molecule RMSD -
and every moiety value is reported under that same mapping, so the parts stay
consistent with the whole instead of each being independently flattered.
"""
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign

EXHAUSTIVENESS = 32
NUM_MODES = 9
SEED = 42
PASS_ADENINE = 2.0   # A, the usual "correct pose" convention


def vina_scores(pdbqt: Path) -> list[float]:
    return [float(l.split()[3]) for l in pdbqt.read_text().splitlines()
            if l.startswith("REMARK VINA RESULT")]


def poses(pdbqt: Path) -> list[Chem.Mol]:
    """Docked poses as one single-conformer RDKit molecule each, heavy atoms only.

    Meeko hands back a single molecule carrying every pose as a conformer, in
    Vina's output order, so the poses are split out here rather than by nudging
    the PDBQTMolecule's internal pose pointer.
    """
    from meeko import PDBQTMolecule, RDKitMolCreate
    pm = PDBQTMolecule.from_file(str(pdbqt), skip_typing=True)
    mols = RDKitMolCreate.from_pdbqt_mol(pm)
    mol = Chem.RemoveAllHs(next(m for m in mols if m is not None))
    out = []
    for cid in range(mol.GetNumConformers()):
        one = Chem.Mol(mol)
        conf = Chem.Conformer(mol.GetConformer(cid))
        one.RemoveAllConformers()
        one.AddConformer(conf, assignId=True)
        out.append(one)
    return out


def load_sdf(path: Path) -> Chem.Mol:
    return Chem.RemoveAllHs(Chem.MolFromMolFile(str(path), removeHs=False))


def moieties(mol: Chem.Mol) -> dict[str, list[int]]:
    phosphate, adenine = [], []
    for at in mol.GetAtoms():
        sym, idx = at.GetSymbol(), at.GetIdx()
        nbrs = at.GetNeighbors()
        if sym == "P":
            phosphate.append(idx)
        elif sym == "O" and nbrs and all(n.GetSymbol() == "P" for n in nbrs):
            phosphate.append(idx)
        elif at.GetIsAromatic():
            adenine.append(idx)
        elif sym == "N" and not at.IsInRing() and \
                any(n.GetIsAromatic() for n in nbrs):
            adenine.append(idx)
    taken = set(phosphate) | set(adenine)
    rest = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in taken]
    parts = {"adenine": adenine, "ribose": rest, "phosphate": phosphate}
    if sum(len(v) for v in parts.values()) != mol.GetNumAtoms():
        raise SystemExit("moiety partition does not cover every heavy atom")
    return parts


def ensemble_summary(ps: list, scores: list, ref: Chem.Mol,
                     prefix: str = "") -> dict:
    """Summarise a 9-pose ensemble against one reference.

    Reports three different poses, because the CDK2 control showed they come
    apart: the **top-scored** pose (what a screen would actually take), the pose
    closest by **whole-molecule** RMSD, and the pose closest by **adenine**.

    The adenine one earns its place. On CDK2, where the crystal settles it, the
    pose matching the crystal to 0.39 A was ranked 7th of 9 - Vina's search found
    the right answer and its scoring function could not pick it out. So "is the
    reference pose anywhere in the ensemble?" is a different and more
    informative question than "is Vina's favourite pose right?", and only the
    adenine measure answers it cleanly: the triphosphate splays for want of an
    Mg2+ and inflates whole-molecule RMSD even for a correct binding mode.
    """
    import pandas as pd
    rows = []
    for i, (pose, sc) in enumerate(zip(ps, scores), start=1):
        row = {"pose": i, "vina_score": sc}
        row.update(rmsd_in_place(pose, ref))
        rows.append(row)
    df = pd.DataFrame(rows)
    top = df[df.pose == 1].iloc[0]
    by_whole = df.loc[df.rmsd.idxmin()]
    by_aden = df.loc[df.rmsd_adenine.idxmin()]
    p = prefix
    return {
        f"{p}n_poses": len(df),
        f"{p}top_vina_score": top.vina_score,
        f"{p}top_rmsd": top.rmsd,
        f"{p}top_rmsd_adenine": top.rmsd_adenine,
        f"{p}top_rmsd_ribose": top.rmsd_ribose,
        f"{p}top_rmsd_phosphate": top.rmsd_phosphate,
        f"{p}top_rmsd_aligned": top.rmsd_aligned,
        f"{p}best_whole_pose": int(by_whole.pose),
        f"{p}best_whole_rmsd": by_whole.rmsd,
        f"{p}best_adenine_pose": int(by_aden.pose),
        f"{p}best_adenine_rmsd": by_aden.rmsd_adenine,
        f"{p}best_adenine_whole": by_aden.rmsd,
        f"{p}best_adenine_score": by_aden.vina_score,
        f"{p}adenine_found": bool(by_aden.rmsd_adenine <= PASS_ADENINE),
        f"{p}adenine_ranked_first": bool(top.rmsd_adenine <= PASS_ADENINE),
        f"{p}score_spread": round(float(df.vina_score.max() - df.vina_score.min()), 2),
        f"{p}adenine_per_pose": " ".join(f"{a:.2f}" for a in df.rmsd_adenine),
    }, df


def _generic_query(ref: Chem.Mol) -> Chem.Mol:
    """Reference as a bond-order-agnostic query, so equivalent atoms can permute.

    A plain substructure match respects bond orders and therefore refuses to
    swap a phosphate `=O` with an `-OH`, even though the terminal oxygens of a
    phosphate are equivalent by resonance. That leaves the RMSD uncorrected for
    the single largest symmetry in ATP: measured that way the AF3 co-folded CDK2
    ATP reads 1.17 A against 1HCK instead of 0.39, all of the difference in the
    triphosphate. Making bonds generic recovers the 24 permutations
    ({O1A,O2A} x {O1B,O2B} x {O1G,O2G,O3G}) that `validate_cdk2_1hck.py`
    enumerates by hand, and reproduces its numbers exactly.

    Chirality is not used for matching, since it is a property of the bonds this
    deliberately discards; ATP's stereocentres are checked at prep time instead,
    in `prepare_receptors.py`, against the CCD descriptor.
    """
    params = Chem.AdjustQueryParameters()
    params.makeBondsGeneric = True
    return Chem.AdjustQueryProperties(Chem.Mol(ref), params)


def rmsd_in_place(probe: Chem.Mol, ref: Chem.Mol, prefix: str = "",
                  parts: dict[str, list[int]] | None = None) -> dict:
    """Symmetry-aware RMSD without aligning, whole molecule and per moiety.

    `parts` defaults to the ATP moiety split, which is what the two docking
    callers want. Pass `parts={}` for a drug-like ligand to get the whole
    molecule only: `moieties` is exact for ATP by construction and refuses
    anything whose atoms it cannot partition into adenine / ribose /
    triphosphate, so it cannot be applied to an Enamine compound.
    """
    parts = moieties(ref) if parts is None else parts
    rc = ref.GetConformer().GetPositions()
    pc = probe.GetConformer().GetPositions()
    matches = probe.GetSubstructMatches(_generic_query(ref), uniquify=False,
                                        maxMatches=50000)
    if not matches:
        raise SystemExit("pose does not match the reference molecular graph")

    def rms(match, idxs):
        d = rc[idxs] - pc[[match[i] for i in idxs]]
        return float(np.sqrt((d ** 2).sum(-1).mean()))

    allidx = list(range(ref.GetNumAtoms()))
    best = min(matches, key=lambda m: rms(m, allidx))
    out = {f"{prefix}rmsd": round(rms(best, allidx), 2)}
    for name, idxs in parts.items():
        out[f"{prefix}rmsd_{name}"] = round(rms(best, idxs), 2) if idxs else np.nan
    # GetBestRMS aligns as a side effect, so it gets a copy
    out[f"{prefix}rmsd_aligned"] = round(
        rdMolAlign.GetBestRMS(Chem.Mol(probe), ref), 2)
    return out
