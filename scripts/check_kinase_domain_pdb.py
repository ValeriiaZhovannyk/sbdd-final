"""Check Pharos Tdark/Tbio kinases for experimental structures of the kinase domain.

For each UniProt accession:
  * keep only protein kinases (incl. pseudokinases and atypical alpha-/histidine-type),
    dropping metabolic / lipid / small-molecule kinases that Pharos files under "Kinase";
  * take the kinase-domain range(s) from UniProt "Domain" features;
  * parse each PDB cross-reference's chain ranges (e.g. "A/B=1-300, C=400-450") and
    compute what fraction of the kinase domain that entry covers.

Output: results/pdb_kinase_domain_check.csv
"""
import json
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
IN_CSV = ROOT / "data/raw/pharos/tdark_tbio_kinases/query_results.csv"
OUT_CSV = ROOT / "results/pdb_kinase_domain_check.csv"
CACHE = ROOT / "data/raw/uniprot_json"

MIN_COV = 0.5  # a PDB entry "covers" the kinase domain if it spans >= 50% of it

# ePK ("Protein kinase", "Protein kinase 1/2", "...; inactive", "...; truncated"),
# alpha-kinases, and the histidine-kinase-like mitochondrial protein kinases (BCKDK/PDKs)
KD_RE = re.compile(r"^(Protein kinase|Alpha-type protein kinase|Histidine kinase)")
PK_KEYWORDS = {"KW-0723", "KW-0829"}  # Ser/Thr-protein kinase, Tyrosine-protein kinase

session = requests.Session()


def fetch(acc: str) -> dict:
    p = CACHE / f"{acc}.json"
    if not p.exists():
        r = session.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=60)
        r.raise_for_status()
        p.write_text(r.text)
    return json.loads(p.read_text())


def chain_ranges(chains: str) -> list[tuple[int, int]]:
    """'A/B=1-300, C=400-450' -> [(1, 300), (400, 450)]"""
    return [(int(a), int(b)) for a, b in re.findall(r"=(\d+)-(\d+)", chains)]


def coverage(dom: tuple[int, int], ranges: list[tuple[int, int]]) -> float:
    lo, hi = dom
    covered = set()
    for a, b in ranges:
        covered.update(range(max(a, lo), min(b, hi) + 1))
    return len(covered) / (hi - lo + 1)


def analyse(acc: str, j: dict) -> dict:
    if "sequence" not in j:
        reason = j.get("inactiveReason", {}).get("inactiveReasonType", j.get("entryType"))
        return {"UniProt": acc, "status": f"inactive ({reason})"}

    kds = [
        (f["description"], f["location"]["start"]["value"], f["location"]["end"]["value"])
        for f in j.get("features", [])
        if f["type"] == "Domain" and KD_RE.match(f.get("description", ""))
    ]
    kws = {k["id"] for k in j.get("keywords", [])}
    is_pk = bool(kds) or bool(kws & PK_KEYWORDS)

    pdbs = []
    for x in j.get("uniProtKBCrossReferences", []):
        if x["database"] != "PDB":
            continue
        props = {p["key"]: p["value"] for p in x.get("properties", [])}
        pdbs.append((x["id"], props.get("Method", ""), props.get("Resolution", ""),
                     chain_ranges(props.get("Chains", ""))))

    row = {
        "UniProt": acc,
        "status": "ok",
        "length": j["sequence"]["length"],
        "is_protein_kinase": is_pk,
        "kinase_domains": "; ".join(f"{d}:{s}-{e}" for d, s, e in kds),
        "n_pdb": len(pdbs),
    }
    if not kds:
        row.update(kd_max_cov=None, n_pdb_kd=None, best_pdb_kd=None)
        return row

    # per PDB entry: best coverage over the protein's kinase domain(s)
    best = [(max(coverage((s, e), rng) for _, s, e in kds), pid, meth, res)
            for pid, meth, res, rng in pdbs]
    best.sort(key=lambda t: -t[0])
    hits = [b for b in best if b[0] >= MIN_COV]
    row.update(
        kd_max_cov=round(best[0][0], 3) if best else 0.0,
        n_pdb_kd=len(hits),
        best_pdb_kd=f"{best[0][1]} ({best[0][2]}, {best[0][3]})" if best and best[0][0] > 0 else None,
    )
    return row


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(IN_CSV)
    with ThreadPoolExecutor(8) as ex:
        entries = list(ex.map(fetch, df["UniProt"]))
    res = pd.DataFrame([analyse(a, j) for a, j in zip(df["UniProt"], entries)])
    out = df.merge(res, on="UniProt", how="left")
    out["kd_structure"] = out["n_pdb_kd"].fillna(0) > 0
    out.to_csv(OUT_CSV, index=False)

    pd.set_option("display.max_rows", 500)
    pd.set_option("display.width", 220)
    pk = out[out["is_protein_kinase"] == True]
    cols = ["Symbol", "Target Development Level", "Novelty", "length", "kinase_domains",
            "n_pdb", "n_pdb_kd", "kd_max_cov", "best_pdb_kd"]
    print(pk.sort_values(["kd_structure", "Target Development Level", "Novelty"],
                         ascending=[True, True, False])[cols].to_string(index=False))
    print(f"\nInactive entries: {out.loc[out.status != 'ok', 'Symbol'].tolist()}")
    print(f"Non-protein kinases dropped: {(out.is_protein_kinase == False).sum()}")
    print("\nProtein kinases: TDL x kinase-domain structure (>= "
          f"{MIN_COV:.0%} domain coverage)\n", pd.crosstab(pk["Target Development Level"], pk["kd_structure"]))
    print(f"\nSaved {OUT_CSV}")


if __name__ == "__main__":
    main()
