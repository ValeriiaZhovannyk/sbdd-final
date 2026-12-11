"""Stage 12b: docking vs co-folding on the four unsolved targets — Report #2.

**This is not a validation and must not be written up as one.** These four
targets were selected for having no experimental structure, so there is no
ground truth to be right or wrong against. What is measured is whether two
independent methods — AF3 co-folding and Vina docking — place ATP in the same
position:

- a **low** RMSD means the two methods agree, which is reassuring but is also
  what two methods failing the same way would look like;
- a **high** RMSD means they disagree, and nothing in that target's own data
  says which one to believe.

The interpretation comes entirely from the CDK2 control
(`atp_redock_control.py`), the one case where both methods can be scored against
a crystal. If Vina reproduces 1HCK well, then divergence here points at the
co-folded pose; if Vina does poorly there, divergence here says little about AF3.
That control row is printed alongside these four for exactly that reason, marked
as the calibration and not as a fifth result.

It also doubles as receptor-prep QC: if Vina cannot place ATP sensibly in a
receptor that has just been stripped, trimmed, protonated and converted, the
prep is broken — better found now than after an Enamine library has been pushed
through the same box.

ATP is the only cognate ligand available: these are Tdark/understudied kinases
with no known ATP-competitive inhibitor to redock instead.

Read adenine first. The receptor PDBQT has no Mg2+, so the triphosphate splays
and inflates the whole-molecule number even when the binding mode is right, and
ATP's 15 active torsions are a lot for Vina's search.

Output: data/prepared/<SYMBOL>_ATP_redock.pdbqt
        results/docking_vs_cofolding.csv
"""
import argparse
import shutil
import subprocess
from pathlib import Path

import pandas as pd

from ligand_rmsd import (EXHAUSTIVENESS, NUM_MODES, PASS_ADENINE, SEED,
                         ensemble_summary, load_sdf, poses, vina_scores)

ROOT = Path(__file__).resolve().parents[1]
JOBS = ROOT / "results/af3_jobs_biology.csv"
PREPARED = ROOT / "data/prepared"
CONTROL = ROOT / "results/atp_redock_control.csv"
OUT = ROOT / "results/docking_vs_cofolding.csv"

BENCHMARK = "CDK2"   # excluded here by exact match, never by prefix - CDK20


def dock(symbol: str, force: bool) -> Path:
    out = PREPARED / f"{symbol}_ATP_redock.pdbqt"
    if out.exists() and not force:
        print(f"  {symbol}: reusing {out.name}")
        return out
    vina = shutil.which("vina")
    if vina is None:
        raise SystemExit("vina not on PATH")
    cmd = [vina, "--receptor", f"{symbol}.pdbqt",
           "--ligand", f"{symbol}_ATP_ref.pdbqt",
           "--config", f"{symbol}.box.txt",
           "--exhaustiveness", str(EXHAUSTIVENESS),
           "--num_modes", str(NUM_MODES), "--seed", str(SEED),
           "--out", out.name]
    print(f"  {symbol}: docking (exhaustiveness {EXHAUSTIVENESS}, seed {SEED})")
    proc = subprocess.run(cmd, cwd=PREPARED, capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"vina failed for {symbol}\n{proc.stdout}\n{proc.stderr}")
    return out


def score(symbol: str, force: bool) -> dict:
    pdbqt = dock(symbol, force)
    ref = load_sdf(PREPARED / f"{symbol}_ATP_ref.sdf")
    summary, _ = ensemble_summary(poses(pdbqt), vina_scores(pdbqt), ref)
    return {"symbol": symbol, **summary}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="re-dock even if output exists")
    args = ap.parse_args()

    jobs = pd.read_csv(JOBS)
    targets = [s for s in jobs.Symbol if s != BENCHMARK]
    print("Docking vs co-folding on the four unsolved targets. No ground truth "
          "here:\nthese numbers are method agreement, not accuracy.\n")
    df = pd.DataFrame([score(s, args.force) for s in targets])
    df.to_csv(OUT, index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    print("\nVina TOP-SCORED pose vs the AF3 co-folded pose (A, in place)")
    print(df[["symbol", "top_vina_score", "top_rmsd", "top_rmsd_adenine",
              "top_rmsd_ribose", "top_rmsd_phosphate", "top_rmsd_aligned",
              "adenine_ranked_first"]].to_string(index=False))

    print("\nCLOSEST pose in the ensemble by adenine - is the co-folded pose "
          "found at all?")
    print(df[["symbol", "best_adenine_pose", "n_poses", "best_adenine_rmsd",
              "best_adenine_whole", "best_adenine_score", "score_spread",
              "adenine_found"]].to_string(index=False))
    print("\nadenine RMSD of every pose, in Vina's own ranking order:")
    for _, r in df.iterrows():
        print(f"  {r.symbol:8s} {r.adenine_per_pose}")

    found, first = df.adenine_found, df.adenine_ranked_first
    print(f"\nCo-folded adenine present in the ensemble (<= {PASS_ADENINE} A): "
          f"{int(found.sum())}/{len(df)}  ({', '.join(df.symbol[found]) or 'none'})")
    print(f"...and ranked FIRST by Vina: "
          f"{int(first.sum())}/{len(df)}  ({', '.join(df.symbol[first]) or 'none'})")
    print("The gap between those two lines is Vina's scoring function, not its "
          "search.")

    if CONTROL.exists():
        c = pd.read_csv(CONTROL)
        t = c[c.pose == 1].iloc[0]
        print("\nCALIBRATION, not a result - CDK2 benchmark, which has a crystal:")
        print(f"  AF3 co-fold vs 1HCK        whole {t.af3_vs_xtal_rmsd}  "
              f"adenine {t.af3_vs_xtal_rmsd_adenine}")
        print(f"  Vina TOP pose vs 1HCK      whole {t.xtal_top_rmsd}  "
              f"adenine {t.xtal_top_rmsd_adenine}"
              f"{'' if t.xtal_adenine_ranked_first else '  <- FAILS the bar'}")
        print(f"  Vina BEST pose vs 1HCK     adenine {t.xtal_best_adenine_rmsd} "
              f"at rank {int(t.xtal_best_adenine_pose)}/{int(t.xtal_n_poses)}")
        print(f"  Vina TOP pose vs co-fold   whole {t.cofold_top_rmsd}  "
              f"adenine {t.cofold_top_rmsd_adenine}")
        print("  Vina's search finds the crystal pose; its ranking does not pick "
              "it out.\n  So read the four rows above on 'present in the "
              "ensemble', not on rank.")
    else:
        print(f"\nNo control yet - run atp_redock_control.py; without it these "
              "four numbers cannot be interpreted.")
    print(f"\nSaved {OUT}")


if __name__ == "__main__":
    main()
