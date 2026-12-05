"""Pre-AF3 sanity check: AlphaFold DB pLDDT at the ATP-site residues.

This is free and runs before spending AF3 jobs. AFDB models are apo, single-chain
and predicted from the same MSAs AF3 would use, so low pLDDT over the kinase
domain or at the catalytic residues is a warning that the AF3 co-fold will also be
poor. It does not replace AF3 - the point of AF3 here is the co-folded ATP + Mg2+.

Per job in results/af3_jobs.csv it reports mean pLDDT over the construct and over
the kinase domain, pLDDT at the G-loop / beta3 Lys / catalytic Asp / DFG / APE and
at UniProt's annotated ATP binding sites, and the length of any low-confidence run
at either terminus of the construct (those get trimmed before PrankWeb anyway).

Output: results/afdb_plddt_check.csv
"""
import json
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
JOBS = ROOT / "results/af3_jobs.csv"
CAND = ROOT / "results/af3_candidates.csv"
UNIPROT = ROOT / "data/raw/uniprot_json"
MODELS = ROOT / "data/structures/afdb"
OUT = ROOT / "results/afdb_plddt_check.csv"

POCKET_BAR = 80   # the AF3 QC bar for pocket pLDDT; applied here to the ATP-site set
LOW = 70          # pLDDT below this is "low confidence"

session = requests.Session()


def afdb_model(acc: str) -> Path:
    p = MODELS / f"AF-{acc}-F1.pdb"
    if not p.exists():
        meta = session.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}",
                           timeout=60)
        meta.raise_for_status()
        url = meta.json()[0]["pdbUrl"]
        r = session.get(url, timeout=120)
        r.raise_for_status()
        p.write_bytes(r.content)
    return p


def plddt_by_residue(path: Path) -> dict[int, float]:
    """pLDDT per residue, read from the CA B-factor column of the AFDB PDB file."""
    out = {}
    for line in path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            out[int(line[22:26])] = float(line[60:66])
    return out


def run_at_end(plddt: dict[int, float], lo: int, hi: int, from_start: bool) -> int:
    rng = range(lo, hi + 1) if from_start else range(hi, lo - 1, -1)
    n = 0
    for i in rng:
        if plddt.get(i, 0) >= LOW:
            break
        n += 1
    return n


def main():
    MODELS.mkdir(parents=True, exist_ok=True)
    jobs = pd.read_csv(JOBS)
    cand = pd.read_csv(CAND).set_index("Symbol")

    rows = []
    for _, j in jobs.iterrows():
        c = cand.loc[j.Symbol]
        plddt = plddt_by_residue(afdb_model(c.UniProt))
        a, b = (int(x) for x in j.job.split("_")[1].split("-"))
        atp = json.loads(c.atp_site) if isinstance(c.atp_site, str) else []

        # catalytic residues: G-loop spans 6, the rest are single functional residues
        cat = {}
        if pd.notna(c.Gloop):
            gl = [plddt.get(int(c.Gloop) + k) for k in range(6)]
            cat["Gloop"] = sum(x for x in gl if x) / max(1, len([x for x in gl if x]))
        for name, col in (("Lys", "VAIK"), ("catD", "cat_loop"), ("DFG", "DFG"),
                          ("APE", "APE")):
            if pd.notna(c[col]):
                cat[name] = plddt.get(int(c[col]))
        site = [plddt.get(p) for p in atp] + [v for v in cat.values() if v]
        site = [x for x in site if x]

        dom = [plddt[i] for i in range(int(c.kd_start), int(c.kd_end) + 1) if i in plddt]
        con = [plddt[i] for i in range(a, b + 1) if i in plddt]

        rows.append({
            "job": j.job, "Symbol": j.Symbol, "TDL": j.TDL, "construct": j.construct,
            "mean_plddt_construct": round(sum(con) / len(con), 1),
            "mean_plddt_kinase_domain": round(sum(dom) / len(dom), 1),
            "atp_site_mean": round(sum(site) / len(site), 1) if site else None,
            "atp_site_min": round(min(site), 1) if site else None,
            **{f"plddt_{k}": round(v, 1) for k, v in cat.items()},
            "atp_annot_plddt": [round(plddt[p], 1) for p in atp if p in plddt],
            "pct_construct_below70": round(100 * sum(x < LOW for x in con) / len(con), 1),
            "low_run_Nterm": run_at_end(plddt, a, b, True),
            "low_run_Cterm": run_at_end(plddt, a, b, False),
        })

    df = pd.DataFrame(rows)
    df["verdict"] = [
        "pass" if r.atp_site_mean >= POCKET_BAR and r.atp_site_min >= LOW
        else "borderline" if r.atp_site_mean >= POCKET_BAR else "fail"
        for r in df.itertuples()]
    df.to_csv(OUT, index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    print(df.to_string(index=False))
    print(f"\nSaved {OUT}")


if __name__ == "__main__":
    main()
