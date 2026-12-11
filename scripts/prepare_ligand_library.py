"""Stage 12: turn the Enamine library into screen-ready 3D ligands.

The delivered files cannot be docked as they stand:

- **The SDF is 2D.** Its header says `RDKit 2D` and every Z coordinate is
  0.0000, so Vina and Meeko have nothing to work with. 3D has to be generated.
- **138 entries are multi-component** (salt or mixture SMILES). Only the parent
  is docked, so each is reduced to its largest fragment. The vendor's own
  `MW (desalted)` column tops out at 544 against a raw 611, which is the same
  138 compounds showing up as the gap.
- **8,730 of 24,000 (36%) have at least one unassigned stereocentre**, median 1
  and up to 6.

**Stereochemistry policy: one isomer per compound** (`--stereo one`, the
default), chosen deterministically, so the screen stays at 24,000 ligands
instead of the ~37,000 full enumeration would give. What this costs is stated
plainly rather than hidden: for those 8,730 compounds the docked configuration
is an arbitrary choice, so a *hit* among them may have been scored in the wrong
configuration, and its stereochemistry has to be revisited before it means
anything. The right place for that is the focused re-dock of the hits
(pipeline step 6), where enumerating a few hundred molecules is cheap -
`--stereo all` is provided for exactly that pass. Do not read a primary-screen
rank for one of these as a statement about a specific enantiomer.

Note also that a plated library compound with an unspecified centre is often
physically a racemate, so a single configuration is not a claim about what is
in the well either.

Determinism: stereoisomer choice and conformer embedding both run from fixed
seeds, and the chosen isomer is written out per compound as
`chosen_smiles`, so any pose can be traced back to the exact molecule docked.

Reads the CSV, not the SDF: the SDF's 2D coordinates are of no use, and its
wedge bonds carry no stereochemistry the SMILES lack (checked over 3,000
compounds - stereo perception is identical). **The CSV's first line is Excel's
`sep=,` hint, not the header**, so it needs `skiprows=1` or every column
collapses into one.

Output: data/enamine/screen_3d/shard_XX.sdf   (gitignored - large)
        results/ligand_library_prep.csv
"""
import argparse
import glob
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.EnumerateStereoisomers import (EnumerateStereoisomers,
                                               StereoEnumerationOptions)
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[1]
OUT_CSV = ROOT / "results/ligand_library_prep.csv"
OUT_DIR = ROOT / "data/enamine/screen_3d"
# Looked for in order; both are gitignored, and CLAUDE.md's documented home for
# the library is data/enamine/.
SEARCH = ["data/enamine", "data/raw/ligands_raw"]

SEED = 42
SHARD = 2000
MAX_CONF_ATTEMPTS = 2


def find_csv() -> Path:
    for rel in SEARCH:
        hits = sorted(glob.glob(str(ROOT / rel / "*.csv")))
        if hits:
            return Path(hits[0])
    raise SystemExit(f"no library CSV found under {' or '.join(SEARCH)}")


def count_unassigned(mol) -> int:
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True,
                                        useLegacyImplementation=False)
    return sum(1 for c in centres if c[1] == "?")


def pick_one_isomer(mol):
    """First isomer in RDKit's deterministic enumeration order.

    onlyUnassigned keeps any stereochemistry the vendor did specify; unspecified
    centres get a fixed, reproducible choice, not a random one.
    """
    opts = StereoEnumerationOptions(onlyUnassigned=True, maxIsomers=1,
                                    unique=True, rand=SEED)
    for iso in EnumerateStereoisomers(mol, options=opts):
        return iso
    return mol


def embed(mol):
    """ETKDGv3 + MMFF (UFF fallback). Returns (mol_with_Hs, energy) or (None, reason)."""
    mol = Chem.AddHs(mol)
    for attempt in range(MAX_CONF_ATTEMPTS):
        params = AllChem.ETKDGv3()
        params.randomSeed = SEED + attempt
        params.useRandomCoords = attempt > 0     # fallback for awkward cages
        if AllChem.EmbedMolecule(mol, params) == 0:
            break
    else:
        return None, "embed_failed"
    try:
        if AllChem.MMFFHasAllMoleculeParams(mol):
            res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500)
            ff = "MMFF94"
        else:
            res = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=500)
            ff = "UFF"
    except Exception as exc:                      # noqa: BLE001
        return None, f"minimise_failed:{type(exc).__name__}"
    converged, energy = res[0]
    mol.SetProp("force_field", ff)
    mol.SetProp("converged", str(converged == 0))
    return mol, energy


def one(task: tuple) -> dict:
    cid, smiles, stereo_mode = task
    row = {"catalog_id": cid, "input_smiles": smiles, "status": "ok",
           "n_unassigned": 0, "desalted": False, "chosen_smiles": None,
           "n_isomers_written": 0, "energy": np.nan, "force_field": None,
           "sdf": None}
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        row["status"] = "parse_failed"
        return row

    if "." in smiles:
        mol = rdMolStandardize.LargestFragmentChooser().choose(mol)
        row["desalted"] = True
    row["n_unassigned"] = count_unassigned(mol)

    if stereo_mode == "one":
        isomers = [pick_one_isomer(mol)]
    else:
        opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True)
        isomers = list(EnumerateStereoisomers(mol, options=opts)) or [mol]

    blocks, energies, ffs, chosen = [], [], [], []
    for i, iso in enumerate(isomers):
        try:
            Chem.AssignStereochemistry(iso, cleanIt=True, force=True)
        except Exception:                          # noqa: BLE001
            pass
        built, info = embed(iso)
        if built is None:
            row["status"] = info
            continue
        name = cid if len(isomers) == 1 else f"{cid}_iso{i + 1}"
        built.SetProp("_Name", name)
        built.SetProp("catalog_id", cid)
        built.SetProp("input_smiles", smiles)
        built.SetProp("chosen_smiles", Chem.MolToSmiles(Chem.RemoveHs(built)))
        built.SetProp("n_unassigned_input", str(row["n_unassigned"]))
        blocks.append(Chem.MolToMolBlock(built, includeStereo=True)
                      + "".join(f">  <{k}>\n{built.GetProp(k)}\n\n"
                                for k in ("catalog_id", "input_smiles",
                                          "chosen_smiles", "n_unassigned_input",
                                          "force_field", "converged"))
                      + "$$$$\n")
        energies.append(info)
        ffs.append(built.GetProp("force_field"))
        chosen.append(built.GetProp("chosen_smiles"))

    if blocks:
        row["status"] = "ok"
        row["n_isomers_written"] = len(blocks)
        row["energy"] = round(float(np.mean(energies)), 2)
        row["force_field"] = ffs[0]
        row["chosen_smiles"] = ";".join(chosen)
        row["_blocks"] = "".join(blocks)
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stereo", choices=["one", "all"], default="one",
                    help="one isomer per compound (default) or enumerate all "
                         "unassigned centres - use 'all' for the hit re-dock")
    ap.add_argument("--limit", type=int, default=None,
                    help="only the first N compounds, for a smoke test")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    csv = find_csv()
    df = pd.read_csv(csv, skiprows=1)          # line 1 is Excel's "sep=," hint
    if args.limit:
        df = df.head(args.limit)
    print(f"library: {csv.relative_to(ROOT)}  ({len(df)} compounds, "
          f"stereo={args.stereo}, seed={SEED})")

    tasks = [(cid, smi, args.stereo)
             for cid, smi in zip(df["Catalog ID"], df["SMILES"])]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for old in OUT_DIR.glob("shard_*.sdf"):
        old.unlink()

    rows, buf, shard = [], [], 0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for n, row in enumerate(pool.map(one, tasks, chunksize=50), start=1):
            block = row.pop("_blocks", None)
            if block:
                buf.append(block)
            row["sdf"] = f"shard_{shard:02d}.sdf" if block else None
            rows.append(row)
            if len(buf) >= SHARD:
                (OUT_DIR / f"shard_{shard:02d}.sdf").write_text("".join(buf))
                buf, shard = [], shard + 1
            if n % 2000 == 0:
                # flush: without it a redirected run shows nothing until the end
                print(f"  {n}/{len(tasks)}", flush=True)
    if buf:
        (OUT_DIR / f"shard_{shard:02d}.sdf").write_text("".join(buf))

    out = pd.DataFrame(rows)
    out.to_csv(OUT_CSV, index=False)

    ok = out[out.status == "ok"]
    print(f"\nprepared {len(ok)}/{len(out)} compounds -> "
          f"{out.n_isomers_written.sum()} 3D structures in "
          f"{len(list(OUT_DIR.glob('shard_*.sdf')))} shards")
    print(f"desalted (largest fragment kept): {int(out.desalted.sum())}")
    print(f"had unassigned stereocentres:     {int((out.n_unassigned > 0).sum())}"
          f"  (median {int(out[out.n_unassigned > 0].n_unassigned.median())}"
          f", max {int(out.n_unassigned.max())})" if (out.n_unassigned > 0).any()
          else "had unassigned stereocentres: 0")
    if args.stereo == "one":
        n_arb = int((out.n_unassigned > 0).sum())
        print(f"\n{n_arb} compounds were docked in an ARBITRARY configuration. "
              "A hit among\nthem must be re-examined with --stereo all before "
              "its rank means anything.")
    bad = out[out.status != "ok"]
    if len(bad):
        print(f"\nfailed: {len(bad)}")
        print(bad.status.value_counts().to_string())
        print("  e.g.", ", ".join(bad.catalog_id.head(5)))
    ff = out[out.force_field.notna()].force_field.value_counts()
    print(f"\nforce field: {ff.to_dict()}")
    print(f"Saved {OUT_CSV}")
    print(f"Saved shards to {OUT_DIR}")


if __name__ == "__main__":
    main()
