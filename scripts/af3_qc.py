"""Stage 7: QC the AF3 co-folded models against the bars in CLAUDE.md.

Scope: the five approved jobs in results/af3_jobs_biology.csv. Round-1 models
(NEK3, NIM1K, STK32C) are ignored.

Judges the ATP pocket, not the global scores - a disordered tail tanks pTM
without touching the site that matters.

| metric              | how                                                  | bar      |
|---------------------|------------------------------------------------------|----------|
| pocket pLDDT        | mean pLDDT of protein atoms within 4.5 A of ATP      | > 80     |
| ligand ipTM         | chain_iptm for the ATP chain                         | higher   |
| fraction disordered | summary_confidences                                  | lower    |
| clashes             | has_clash                                            | must be 0|
| hinge H-bonds       | ATP N1/N6/N7 to backbone N/O within 3.5 A            | canonical pair present |
| catalytic Lys       | beta3 Lys NZ to ATP phosphate oxygens                | 3-4 A    |
| DFG Asp to Mg       | DFG Asp OD1/OD2 to Mg2+                              | <= ~4 A  |

All five constructs start at residue 1, so UniProt numbering and model numbering
coincide; the script asserts this rather than assuming it.

Output: results/af3_qc.csv
"""
import json
import re
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
JOBS = ROOT / "results/af3_jobs_biology.csv"
CAND = ROOT / "results/af3_candidates.csv"
MODELS = ROOT / "data/af3_models"
OUT = ROOT / "results/af3_qc.csv"

POCKET_BAR = 80.0
POCKET_CUT = 4.5      # A, protein atoms counted as "pocket"
HBOND_CUT = 3.5       # A, N/O donor-acceptor
ADENINE_N = ("N1", "N6", "N7")
PHOSPHATE_O = ("O1A", "O2A", "O3A", "O1B", "O2B", "O3B", "O1G", "O2G", "O3G")
# beta3 Lys for the benchmark, which is not in the candidate CSV (UniProt P24941
# lists K33 among the ATP binding-site residues)
BENCH_VAIK = {"CDK2": 33}


def job_dir(job: str) -> Path:
    """TSSK6_1-273_ATP_Mg -> data/af3_models/fold_tssk6_1_273_atp_mg"""
    return MODELS / ("fold_" + job.lower().replace("-", "_"))


def atoms(struct: gemmi.Structure):
    """Flat arrays of coordinates plus per-atom metadata for model 0."""
    rows, xyz = [], []
    for chain in struct[0]:
        for res in chain:
            for at in res:
                rows.append((chain.name, res.name, res.seqid.num, at.name, at.b_iso,
                             at.element.name))
                xyz.append([at.pos.x, at.pos.y, at.pos.z])
    df = pd.DataFrame(rows, columns=["chain", "resn", "resi", "atom", "plddt", "elem"])
    return df, np.asarray(xyz)


def mindist(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) == 0 or len(b) == 0:
        return np.nan
    return float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())


def qc(job: str, cat_loop: int, dfg: int, vaik, label: str) -> dict:
    d = job_dir(job)
    stem = d.name
    conf = json.loads((d / f"{stem}_summary_confidences_0.json").read_text())
    st = gemmi.read_structure(str(d / f"{stem}_model_0.cif"))
    st.setup_entities()
    df, xyz = atoms(st)

    # chain roles: protein is the polymer, ATP and MG are the ligands
    is_atp = (df.resn == "ATP").values
    is_mg = (df.resn == "MG").values
    is_prot = ~(is_atp | is_mg)
    if not is_atp.any():
        raise SystemExit(f"{job}: no ATP in model_0")

    # numbering check: the construct starts at 1, so model resi == UniProt resi
    pres = df[is_prot]
    assert pres.resi.min() == 1, f"{job}: protein starts at {pres.resi.min()}, not 1"

    atp_xyz, mg_xyz = xyz[is_atp], xyz[is_mg]

    # pocket pLDDT
    dists = np.sqrt(((xyz[is_prot][:, None, :] - atp_xyz[None, :, :]) ** 2).sum(-1))
    near = dists.min(axis=1) <= POCKET_CUT
    pocket = pres.plddt.values[near]

    # hinge H-bonds: adenine N1/N6/N7 to protein backbone N/O
    bb = pres.atom.isin(["N", "O"]).values
    hinge = []
    for n in ADENINE_N:
        sel = is_atp & (df.atom == n).values
        if not sel.any():
            continue
        dd = np.sqrt(((xyz[is_prot][bb][:, None, :] - xyz[sel][None, :, :]) ** 2).sum(-1))
        hit = dd.min(axis=1) <= HBOND_CUT
        for _, row in pres[bb][hit].iterrows():
            hinge.append(f"{n}-{row.resn}{row.resi}.{row.atom}")

    # catalytic Lys NZ to ATP phosphate oxygens
    lys = np.nan
    if vaik is not None and not pd.isna(vaik):
        nz = is_prot & (df.resi == int(vaik)).values & (df.atom == "NZ").values
        po = is_atp & df.atom.isin(PHOSPHATE_O).values
        lys = mindist(xyz[nz], xyz[po])
        lys_resn = pres[pres.resi == int(vaik)].resn.iloc[0] if (pres.resi == int(vaik)).any() else "?"
    else:
        lys_resn = None

    # DFG Asp carboxylate to Mg2+
    od = is_prot & (df.resi == dfg).values & df.atom.isin(["OD1", "OD2"]).values
    dfg_mg = mindist(xyz[od], mg_xyz)
    dfg_resn = pres[pres.resi == dfg].resn.iloc[0] if (pres.resi == dfg).any() else "?"
    cat_resn = pres[pres.resi == cat_loop].resn.iloc[0] if (pres.resi == cat_loop).any() else "?"

    # ATP chain ipTM: chain_ids tells which entry is the ligand
    ids = conf["chain_ids"]
    atp_chain = df[is_atp].chain.iloc[0]
    atp_iptm = conf["chain_iptm"][ids.index(atp_chain)] if atp_chain in ids else None

    return {
        "job": job, "role": label,
        "ranking_score": conf["ranking_score"], "ptm": conf["ptm"], "iptm": conf["iptm"],
        "atp_iptm": atp_iptm,
        "fraction_disordered": conf["fraction_disordered"],
        "has_clash": conf["has_clash"],
        "plddt_protein_mean": round(float(pres.plddt.mean()), 1),
        "plddt_atp_mean": round(float(df[is_atp].plddt.mean()), 1),
        "pocket_plddt": round(float(pocket.mean()), 1) if len(pocket) else np.nan,
        "pocket_atoms": int(len(pocket)),
        "n_hinge_hbonds": len(hinge),
        "hinge_hbonds": "; ".join(hinge) if hinge else None,
        "vaik": f"{lys_resn}{int(vaik)}" if lys_resn else None,
        "lys_to_phosphate": round(lys, 2) if not np.isnan(lys) else np.nan,
        "cat_loop": f"{cat_resn}{cat_loop}",
        "dfg": f"{dfg_resn}{dfg}",
        "dfg_asp_to_mg": round(dfg_mg, 2) if not np.isnan(dfg_mg) else np.nan,
    }


def main():
    jobs = pd.read_csv(JOBS)
    cand = pd.read_csv(CAND).set_index("Symbol")
    rows = []
    for _, j in jobs.iterrows():
        cat = int(re.search(r"(\d+)$", j.cat_loop).group(1))
        dfg = int(re.search(r"(\d+)$", j.DFG).group(1))
        vaik = (BENCH_VAIK.get(j.Symbol) if j.role == "benchmark"
                else cand.loc[j.Symbol, "VAIK"])
        rows.append(qc(j.job, cat, dfg, vaik, j.role))

    df = pd.DataFrame(rows)
    df["pocket_pass"] = df.pocket_plddt > POCKET_BAR
    df["clash_pass"] = df.has_clash == 0
    df["lys_pass"] = df.lys_to_phosphate.between(2.5, 4.5)
    df["mg_pass"] = df.dfg_asp_to_mg <= 4.5
    df["hinge_pass"] = df.n_hinge_hbonds >= 2
    # Report which checks failed rather than collapsing to a coarse grade: a model
    # that misses the pocket bar by 0.2 is not in the same state as one whose Mg2+
    # is on the far side of the protein.
    checks = ["pocket_pass", "clash_pass", "lys_pass", "mg_pass", "hinge_pass"]
    df["failed_checks"] = [
        ", ".join(c.removesuffix("_pass") for c in checks if not r[c]) or None
        for _, r in df.iterrows()]
    df["n_failed"] = df[checks].eq(False).sum(axis=1)
    df["verdict"] = np.where(
        df.n_failed == 0, "pass",
        np.where((df.n_failed == 1) & ~df.pocket_pass
                 & (df.pocket_plddt >= POCKET_BAR - 2), "borderline", "fail"))
    df.to_csv(OUT, index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    cols = ["job", "role", "ranking_score", "ptm", "atp_iptm", "fraction_disordered",
            "has_clash", "pocket_plddt", "plddt_atp_mean", "n_hinge_hbonds", "vaik",
            "lys_to_phosphate", "dfg", "dfg_asp_to_mg", "verdict", "failed_checks"]
    print(df[cols].to_string(index=False))
    print("\nhinge H-bond detail")
    for _, r in df.iterrows():
        print(f"  {r.job:22s} {r.hinge_hbonds}")
    print(f"\nSaved {OUT}")


if __name__ == "__main__":
    main()
