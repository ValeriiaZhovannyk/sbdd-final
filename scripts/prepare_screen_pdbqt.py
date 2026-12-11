"""Convert a target's screen set from 3D SDF to PDBQT for Vina.

`prepare_ligand_library.py` builds 3D structures and `filter_library.py` picks
each target's screen set, but both work in SDF and Vina reads only PDBQT. This
is the missing link, and it is also where the project's recurring lesson lands
for the third time: **you can only dock what was actually built.**

- `prepare_ligand_library.py` failed to embed 44 of 24,000, 11 of them inside
  `pass_core`, which is why `filter_library.py` carries `has_3d`.
- Meeko can fail on its own account here, so this script records `has_pdbqt`
  the same way rather than assuming a 3D structure converts.

Without that column a failure is silent: Vina is never asked to dock the
compound, no error is raised, and every "screened N compounds" figure is quietly
wrong. The funnel reports chemistry, 3D availability and PDBQT conversion as
three separate things.

**One conversion serves all five targets.** The per-target sets differ only by a
heavy-atom cap, so they are nested, and TSSK6's set (the largest cap, 57) is a
strict superset of the other four - verified here before converting. So the
default target is TSSK6 and the output is reusable for CDK20, PDIK1L, SBK2 and
the CDK2 control without reconverting anything.

Hydrogens come from the shards, which were built with explicit Hs for the MMFF94
minimisation, so nothing is re-protonated here and the docked molecule is exactly
the one `prepare_ligand_library.py` recorded in `chosen_smiles`.

Output: data/enamine/screen_pdbqt/<SYMBOL>/<catalog_id>.pdbqt (gitignored)
        results/screen_pdbqt_prep.csv
"""
import argparse
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[1]
SHARDS = ROOT / "data/enamine/screen_3d"
SETS = ROOT / "data/enamine/screen_sets"
OUTDIR = ROOT / "data/enamine/screen_pdbqt"
OUT = ROOT / "results/screen_pdbqt_prep.csv"


def check_superset(target: str) -> None:
    sets = {f.stem: set(pd.read_csv(f)["Catalog ID"]) for f in SETS.glob("*.csv")}
    if target not in sets:
        raise SystemExit(f"no screen set for {target}; have {sorted(sets)}")
    t = sets[target]
    not_covered = {k: len(v - t) for k, v in sets.items() if not v <= t}
    if not_covered:
        print(f"NOTE: {target}'s set does not cover {not_covered} - those "
              f"targets need their own run")
    else:
        print(f"{target}'s set ({len(t)}) covers every other screen set, so "
              f"this output is reusable for all of them")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default="TSSK6",
                    help="screen set to convert (default TSSK6, the superset)")
    ap.add_argument("--limit", type=int, default=0,
                    help="stop after N conversions (for a smoke test)")
    ap.add_argument("--force", action="store_true",
                    help="reconvert compounds whose PDBQT already exists")
    args = ap.parse_args()

    from meeko import MoleculePreparation, PDBQTWriterLegacy

    check_superset(args.target)
    want = set(pd.read_csv(SETS / f"{args.target}.csv")["Catalog ID"])
    outdir = OUTDIR / args.target
    outdir.mkdir(parents=True, exist_ok=True)

    shards = sorted(SHARDS.glob("shard_*.sdf"))
    if not shards:
        raise SystemExit(f"no shards in {SHARDS} - run prepare_ligand_library.py")
    print(f"converting {len(want)} compounds from {len(shards)} shards "
          f"-> {outdir.relative_to(ROOT)}")

    prep = MoleculePreparation()
    RDLogger.DisableLog("rdApp.warning")
    rows, seen, done = [], set(), 0
    for shard in shards:
        for mol in Chem.SDMolSupplier(str(shard), removeHs=False):
            if mol is None:
                continue
            cid = mol.GetProp("catalog_id") if mol.HasProp("catalog_id") \
                else mol.GetProp("_Name")
            if cid not in want:
                continue
            seen.add(cid)
            path = outdir / f"{cid}.pdbqt"
            if path.exists() and not args.force:
                txt = path.read_text()
                rows.append({"catalog_id": cid, "shard": shard.name,
                             "has_pdbqt": True, "reused": True,
                             "n_torsions": next((int(l.split()[1]) for l in
                                                 txt.splitlines()
                                                 if l.startswith("TORSDOF")), None),
                             "error": ""})
                continue
            try:
                setups = prep.prepare(mol)
                if not setups:
                    raise RuntimeError("meeko returned no setup")
                txt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
                if not ok:
                    raise RuntimeError(err or "writer reported failure")
                path.write_text(txt)
                rows.append({"catalog_id": cid, "shard": shard.name,
                             "has_pdbqt": True, "reused": False,
                             "n_torsions": next((int(l.split()[1]) for l in
                                                 txt.splitlines()
                                                 if l.startswith("TORSDOF")), None),
                             "error": ""})
            except Exception as exc:                      # noqa: BLE001
                rows.append({"catalog_id": cid, "shard": shard.name,
                             "has_pdbqt": False, "reused": False,
                             "n_torsions": None,
                             "error": f"{type(exc).__name__}: {exc}"[:200]})
            done += 1
            if done % 2000 == 0:
                print(f"  {done} converted")
            if args.limit and done >= args.limit:
                break
        if args.limit and done >= args.limit:
            break
    RDLogger.EnableLog("rdApp.warning")

    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)

    n_ok = int(df.has_pdbqt.sum())
    missing = want - seen
    print(f"\nscreen set           {len(want)}")
    print(f"found in shards      {len(seen)}")
    print(f"PDBQT written        {n_ok}")
    print(f"conversion failures  {len(df) - n_ok}")
    if missing and not args.limit:
        print(f"\nIN THE SET BUT NOT IN ANY SHARD: {len(missing)} - "
              f"{sorted(missing)[:5]}\nfilter_library.py's has_3d check should "
              f"have excluded these; re-run it after\nprepare_ligand_library.py.")
    if len(df) - n_ok:
        print("\nfailures (these must be excluded from the screen, not "
              "silently skipped):")
        print(df[~df.has_pdbqt][["catalog_id", "error"]].to_string(index=False))
    if not df.empty and n_ok:
        t = df[df.has_pdbqt].n_torsions.dropna()
        print(f"\ntorsions: median {t.median():.0f}  max {t.max():.0f}  "
              f"(the <= 8 rotatable-bond filter keeps the search cheap)")
    print(f"\nSaved {OUT}")


if __name__ == "__main__":
    main()
