"""Stage 10: does a method that never saw the ligand rank the ATP site first?

The co-folded ATP already defines the docking box (`--box_enveloping`), so pocket
detection is **not** needed to dock. Its value is as an unbiased check: P2Rank
and fpocket are given the stripped apo receptor, with no ligand anywhere in the
input, and the question is whether the site they rank first is the ATP site.
Report it that way - do not imply the box came from pocket detection.

Scoring, per target:

- the ATP-contact residue set is every apo residue within 4.5 A of the co-folded
  ATP (the same cut af3_qc.py and prepare_receptors.py use)
- `recall` is the fraction of that set recovered by a predicted pocket
- the **ATP pocket** is the predicted pocket with the highest recall
- `atp_pocket_rank` 1 means the method's own top-ranked pocket is the ATP site,
  which is the success criterion in CLAUDE.md
- `score_margin` is the top pocket's score over the runner-up's: a site ranked
  first by a hair is a weaker claim than one ranked first by 10x

Pocket centre to ATP centroid distance is reported too, but recall is the
primary measure - a centre can sit a few A off while the residue set is right,
because a pocket centre is a centroid of surface points and ATP is elongated.

Two methods, deliberately independent: P2Rank is machine-learned, fpocket is
geometric (Voronoi alpha spheres). Agreement between them is much stronger
evidence than either alone. DoGSiteScorer adds a druggability score that neither
gives and has no CLI - it is a manual web submission, tracked separately.

Inputs:  results/p2rank/<SYMBOL>/<SYMBOL>_apo.pdb_predictions.csv
         results/fpocket/<SYMBOL>_apo_out/<SYMBOL>_apo_info.txt  (if present)
Output:  results/pocket_detection.csv
"""
import re
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
JOBS = ROOT / "results/af3_jobs_biology.csv"
MODELS = ROOT / "data/af3_models"
PREPARED = ROOT / "data/prepared"
P2RANK = ROOT / "results/p2rank"
FPOCKET = ROOT / "results/fpocket"
OUT = ROOT / "results/pocket_detection.csv"

CONTACT_CUT = 4.5


def job_dir(job: str) -> Path:
    return MODELS / ("fold_" + job.lower().replace("-", "_"))


def atp_xyz(job: str) -> np.ndarray:
    """Co-folded ATP coordinates from model_0 - the ground truth, never an input."""
    st = gemmi.read_structure(str(job_dir(job) / f"{job_dir(job).name}_model_0.cif"))
    st.setup_entities()
    for chain in st[0]:
        for res in chain:
            if res.name == "ATP":
                return np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res])
    raise SystemExit(f"{job}: no ATP in model_0")


def apo_residues(symbol: str) -> dict[int, np.ndarray]:
    """The apo receptor actually handed to the pocket finders."""
    st = gemmi.read_structure(str(PREPARED / f"{symbol}_apo.pdb"))
    st.setup_entities()
    out = {}
    for chain in st[0]:
        for res in chain:
            out[res.seqid.num] = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res])
    return out


def contact_residues(res: dict[int, np.ndarray], atp: np.ndarray) -> set[int]:
    return {num for num, xyz in res.items()
            if np.sqrt(((xyz[:, None, :] - atp[None, :, :]) ** 2).sum(-1)).min()
            <= CONTACT_CUT}


def read_p2rank(symbol: str) -> pd.DataFrame:
    """P2Rank predictions. Built from the exact symbol - never glob, CDK2 is a
    prefix of CDK20 and a glob would silently score the wrong protein."""
    path = P2RANK / symbol / f"{symbol}_apo.pdb_predictions.csv"
    if not path.exists():
        return pd.DataFrame()
    df = pd.read_csv(path, skipinitialspace=True)
    df.columns = [c.strip() for c in df.columns]
    df["resi"] = [
        {int(m) for m in re.findall(r"A_(-?\d+)", str(r))} if pd.notna(r) else set()
        for r in df.residue_ids]
    df["center"] = list(np.c_[df.center_x, df.center_y, df.center_z])
    return df[["rank", "score", "probability", "resi", "center"]]


def read_fpocket(symbol: str) -> pd.DataFrame:
    """fpocket pockets from its info file plus the per-pocket atom PDBs."""
    base = FPOCKET / f"{symbol}_apo_out"
    info = base / f"{symbol}_apo_info.txt"
    if not info.exists():
        return pd.DataFrame()
    scores = {}
    cur = None
    for line in info.read_text().splitlines():
        m = re.match(r"Pocket\s+(\d+)\s*:", line)
        if m:
            cur = int(m.group(1))
            scores[cur] = {}
        elif cur and ":" in line:
            k, v = line.split(":", 1)
            try:
                scores[cur][k.strip()] = float(v)
            except ValueError:
                pass
    rows = []
    for num, vals in scores.items():
        atoms = base / "pockets" / f"pocket{num}_atm.pdb"
        resi, xyz = set(), []
        if atoms.exists():
            for line in atoms.read_text().splitlines():
                if line.startswith(("ATOM", "HETATM")):
                    resi.add(int(line[22:26]))
                    xyz.append([float(line[30:38]), float(line[38:46]),
                                float(line[46:54])])
        rows.append({
            "rank": num,
            "score": vals.get("Score", np.nan),
            "probability": vals.get("Druggability Score", np.nan),
            "resi": resi,
            "center": np.mean(xyz, axis=0) if xyz else np.array([np.nan] * 3),
        })
    return pd.DataFrame(rows).sort_values("rank").reset_index(drop=True)


def score_method(df: pd.DataFrame, contacts: set[int], atp: np.ndarray,
                 method: str, rank_col: str) -> dict:
    """Locate the ATP pocket, then ask where each method's own ranking puts it.

    `rank_col` is the measure the method should be judged on, descending:

    - P2Rank: `score`, its single ranked output, which its `rank` column already
      reflects.
    - fpocket: `probability`, the Druggability Score. fpocket's pocket *numbers*
      are its default `Score` order, which is not a druggability ranking and
      buries the ATP site in the teens and twenties; its own documentation points
      at the Druggability Score for drug targets. Both ranks are reported, since
      the gap between them is the finding.

    No ratio margin is taken on fpocket's `Score`: it is signed and goes
    negative, so a ratio of it is meaningless. The ATP pocket's measure and the
    best competing pocket's measure are reported instead, which is what a margin
    was standing in for anyway.
    """
    if df.empty:
        return {f"{method}_n_pockets": 0}
    centroid = atp.mean(axis=0)
    df = df.copy()
    df["recall"] = [len(r & contacts) / len(contacts) for r in df.resi]
    df["center_to_atp"] = [float(np.linalg.norm(np.asarray(c, float) - centroid))
                           for c in df.center]

    best = df.loc[df.recall.idxmax()]
    order = df.sort_values(rank_col, ascending=False).reset_index(drop=True)
    judged_rank = int(order.index[order["rank"] == best["rank"]][0]) + 1
    others = df[df["rank"] != best["rank"]]
    best_other = float(others[rank_col].max()) if len(others) else np.nan

    return {
        f"{method}_n_pockets": len(df),
        f"{method}_atp_pocket_rank": judged_rank,
        f"{method}_atp_pocket_rank_native": int(best["rank"]),
        f"{method}_atp_pocket_recall": round(float(best.recall), 2),
        f"{method}_atp_pocket_score": round(float(best.score), 2),
        f"{method}_atp_pocket_drug": (round(float(best.probability), 3)
                                      if pd.notna(best.probability) else np.nan),
        f"{method}_atp_center_to_atp": round(float(best.center_to_atp), 1),
        f"{method}_best_other_{rank_col}": (round(best_other, 3)
                                            if not np.isnan(best_other) else np.nan),
        f"{method}_ranked_by": rank_col,
        f"{method}_top_is_atp": judged_rank == 1,
    }


def main():
    jobs = pd.read_csv(JOBS)
    rows = []
    for _, j in jobs.iterrows():
        atp = atp_xyz(j.job)
        res = apo_residues(j.Symbol)
        contacts = contact_residues(res, atp)
        row = {"symbol": j.Symbol, "role": j.role,
               "n_contact_res": len(contacts),
               "contact_res": " ".join(str(n) for n in sorted(contacts))}
        row.update(score_method(read_p2rank(j.Symbol), contacts, atp,
                                "p2rank", "score"))
        row.update(score_method(read_fpocket(j.Symbol), contacts, atp,
                                "fpocket", "probability"))
        rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    for method, label, extra in [
            ("p2rank", "P2Rank 2.5.1 (ML, config alphafold), ranked by score",
             "best_other_score"),
            ("fpocket", "fpocket 4.2.2 (geometric, alpha spheres), "
                        "ranked by Druggability Score", "best_other_probability")]:
        if df.get(f"{method}_n_pockets", pd.Series([0])).sum() == 0:
            print(f"\n{label}: not run")
            continue
        print(f"\n{label}")
        show = ["symbol", "role", "n_contact_res", f"{method}_n_pockets",
                f"{method}_atp_pocket_rank", f"{method}_atp_pocket_rank_native",
                f"{method}_atp_pocket_recall", f"{method}_atp_pocket_score",
                f"{method}_atp_pocket_drug", f"{method}_atp_center_to_atp",
                f"{method}_{extra}", f"{method}_top_is_atp"]
        print(df[[c for c in show if c in df]].to_string(index=False))

    if df.get("fpocket_n_pockets", pd.Series([0])).sum():
        print("\nfpocket: rank_native is its own pocket numbering, i.e. its default")
        print("Score order, which is not a druggability ranking - hence the gap.")
        agree = df.p2rank_top_is_atp & df.fpocket_top_is_atp
        print(f"\nBoth methods rank the ATP site first: {int(agree.sum())}/{len(df)}"
              f"  ({', '.join(df.symbol[agree])})")
        loc = df.fpocket_atp_pocket_recall >= 0.8
        print(f"Both methods LOCATE it (recall >= 0.8): "
              f"{int((df.p2rank_atp_pocket_recall.ge(0.8) & loc).sum())}/{len(df)}")
        for _, r in df[~df.fpocket_top_is_atp].iterrows():
            print(f"  {r.symbol}: fpocket ranks it {r.fpocket_atp_pocket_rank} by "
                  f"druggability ({r.fpocket_atp_pocket_drug} vs "
                  f"{r.fpocket_best_other_probability} for its top pocket), "
                  f"though recall is {r.fpocket_atp_pocket_recall}")
    print(f"\nSaved {OUT}")


if __name__ == "__main__":
    main()
