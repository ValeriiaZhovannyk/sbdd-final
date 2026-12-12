"""Pack everything a second machine needs to run the screen, and nothing else.

The screen's inputs are gitignored - the receptor PDBQT, the box, and 10,694
ligand PDBQTs - so `git clone` on the other machine gets the scripts but not the
data. This builds one archive of exactly the missing pieces, to unpack at the
repo root there.

    uv run python scripts/pack_screen_inputs.py --target TSSK6

Then on the other machine:

    git clone <repo> && cd sbdd-final
    tar xzf screen_inputs_TSSK6.tar.gz          # unpack at the repo root
    uv sync
    uv run python scripts/run_screen.py --target TSSK6 --dry-run

The archive deliberately excludes the Enamine library itself and the 3D shards.
Those are the account-gated vendor files and are not needed to dock - the PDBQTs
are already built from them. Keeping them out is also what keeps this archive
small enough to move around.

A manifest with per-file sizes and a SHA-256 of the archive are printed, so the
far end can confirm it got everything.
"""
import argparse
import hashlib
import io
import sys
import tarfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

READ_ME = """\
Screen inputs for {target}
==========================

Unpack this at the ROOT of the sbdd-final repo (the folder holding
pyproject.toml), not inside data/ - the paths below are repo-relative:

    tar xzf {archive}

Contents ({n_files} files, {mb:.1f} MB uncompressed):
  data/prepared/{target}.pdbqt            receptor
  data/prepared/{target}_p8.box.txt       docking box (padding 8, the screen box)
  data/prepared/{target}_p8.box.pdb       the same box as a viewable PDB
  data/enamine/screen_pdbqt/{target}/     {n_lig} ligand PDBQTs

These are gitignored in the repo, which is why they travel separately.

Then:
    uv sync
    uv run python scripts/run_screen.py --target {target} --dry-run
    uv run python scripts/run_screen.py --target {target} --limit 20

and when that looks right, in the background:
    nohup uv run python scripts/run_screen.py --target {target} \\
        > results/screen_{target}.log 2>&1 &

You need AutoDock Vina on PATH. Use the static binary from the AutoDock Vina
GitHub releases or conda-forge - the PyPI `vina` package needs compilation and
usually fails. Vina is CPU-only; there is no GPU or MPS path for it.

Built {when} from {source}
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default="TSSK6")
    ap.add_argument("--out", default=None, help="archive path")
    args = ap.parse_args()
    t = args.target

    receptor = ROOT / f"data/prepared/{t}.pdbqt"
    box = ROOT / f"data/prepared/{t}_p8.box.txt"
    boxpdb = ROOT / f"data/prepared/{t}_p8.box.pdb"
    ligdir = ROOT / f"data/enamine/screen_pdbqt/{t}"

    required = [receptor, box, ligdir]
    missing = [str(p.relative_to(ROOT)) for p in required if not p.exists()]
    if missing:
        sys.exit("missing: " + ", ".join(missing) +
                 "\nRun prepare_docking.py and prepare_screen_pdbqt.py first.")

    ligs = sorted(ligdir.glob("*.pdbqt"))
    if not ligs:
        sys.exit(f"no ligand PDBQTs in {ligdir}")

    members = [receptor, box] + ([boxpdb] if boxpdb.exists() else []) + ligs
    total = sum(p.stat().st_size for p in members)
    archive = Path(args.out) if args.out else ROOT / f"screen_inputs_{t}.tar.gz"

    readme = READ_ME.format(
        target=t, archive=archive.name, n_files=len(members),
        mb=total / 1048576, n_lig=len(ligs),
        when=time.strftime("%Y-%m-%d %H:%M"), source=ROOT.name)

    print(f"packing {len(members):,} files ({total / 1048576:.1f} MB) -> "
          f"{archive.name}")
    with tarfile.open(archive, "w:gz") as tar:
        for p in members:
            tar.add(p, arcname=str(p.relative_to(ROOT)))
        info = tarfile.TarInfo(f"SCREEN_INPUTS_{t}_README.txt")
        data = readme.encode()
        info.size = len(data)
        info.mtime = int(time.time())
        tar.addfile(info, io.BytesIO(data))

    size = archive.stat().st_size
    h = hashlib.sha256()
    with archive.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)

    print(f"\n{archive}")
    print(f"  {size / 1048576:.1f} MB compressed "
          f"({100 * size / total:.0f}% of {total / 1048576:.1f} MB)")
    print(f"  sha256 {h.hexdigest()}")
    print(f"  {len(ligs):,} ligands + receptor + box + a README")
    print("\nThe archive is gitignored (screen_inputs_*.tar.gz) - move it by "
          "scp, a USB\nstick or a file-share, not through the repo.")
    print(f"\nOn the other machine, at the repo root:\n  tar xzf {archive.name}")


if __name__ == "__main__":
    main()
