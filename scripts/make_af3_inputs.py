"""Build AlphaFold3 job files for the selected targets (protein + ATP + Mg2+).

Reads results/af3_candidates.csv (written by select_af3_targets.py) and emits
either one combined AlphaFold Server file or one JSON per protein for local AF3.

Constructs follow the convention that worked in the first round: proteins whose
kinase domain is a small part of the chain are trimmed to the domain plus PAD
residues each side, since the extra domains do not help the ATP site and hurt the
model. Short single-domain proteins go in full length. Borderline cases get both,
so the QC step can show that trimming did not change the fold.

Positive controls (--benchmark) are not drug targets and are not in the candidate
CSV: their kinase domain is read straight from UniProt and the same construct rules
apply. They exist because every candidate was chosen for having no experimental
structure, so the queue alone cannot measure whether AF3 or Vina got it right.

Usage:  uv run python scripts/make_af3_inputs.py --queue biology --benchmark CDK2
"""
import argparse
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CAND = ROOT / "results/af3_candidates.csv"
CACHE = ROOT / "data/raw/uniprot_json"
OUT = ROOT / "data/af3_inputs"

# Default shortlist, used when --all is not given: the 3 Tdark candidates in tier A
# plus the 3 highest-novelty Tbio ones. The size of 6 is arbitrary, chosen to fit an
# AlphaFold Server daily quota, and Pharos Novelty is a weak ranking (it measures
# absence of literature, which is what made the retrogenes rank first). Prefer
# picking from results/af3_candidates.csv on biology plus ident_to_solved.
KEEP = ["PDIK1L", "SBK2", "NRK", "PSKH1", "TSSK4", "NEK11"]

# Named queues. "biology" is the approved queue after the stage-5 triage: the two
# tier-1 targets plus two Tdark whitespace candidates. NRK is the third Tdark gene
# in tier 2 but is deliberately excluded: 59.5% identity to MINK1 is barely inside
# the redundancy cut, it is the only "borderline" row in the pLDDT check (G-loop 67),
# and at 1582 aa it is the only one needing an unverified trim.
QUEUES = {
    "biology": ["TSSK6", "CDK20", "PDIK1L", "SBK2"],
}

# Positive controls, which are NOT drug targets and are not in af3_candidates.csv.
# Every candidate was selected for having no experimental structure, so nothing in
# the queue can say whether AF3 co-folding or Vina docking got the answer right.
# A kinase solved WITH ATP + Mg2+ run through the identical pipeline supplies that
# ground truth, which is what makes the docking-vs-co-folding comparison mean
# anything.
# symbol -> (UniProt accession, reference PDB, why)
BENCHMARKS = {
    "CDK2": ("P24941", "1HCK",
             "human CDK2 with ATP + Mg2+ at 1.9 A; also the closest solved relative "
             "of the tier-1 oncology target CDK20"),
}

PAD = 25            # residues either side of the UniProt kinase domain
# Manual construct overrides from results/afdb_plddt_check.csv, which reports the
# length of any low-confidence run at either terminus. NRK's padded construct
# starts with 16 residues below pLDDT 70, so it starts at the domain instead.
CONSTRUCT_OVERRIDE = {"NRK": (17, 338)}
TRIM_IF_EXTRA = 120  # trim when the chain carries this much more than the domain
BOTH_IF_UNDER = 450  # also submit full length when the whole chain is this short
MG_COUNT = 1


def sequence(acc: str) -> str:
    return json.loads((CACHE / f"{acc}.json").read_text())["sequence"]["value"]


def server_job(name: str, seq: str) -> dict:
    return {
        "name": name, "modelSeeds": [], "dialect": "alphafoldserver", "version": 1,
        "sequences": [
            {"proteinChain": {"sequence": seq, "count": 1}},
            {"ligand": {"ligand": "CCD_ATP", "count": 1}},
            {"ion": {"ion": "MG", "count": MG_COUNT}},
        ],
    }


def local_job(name: str, seq: str) -> dict:
    seqs = [{"protein": {"id": "A", "sequence": seq}},
            {"ligand": {"id": "B", "ccdCodes": ["ATP"]}}]
    for i in range(MG_COUNT):
        seqs.append({"ligand": {"id": "CDEFG"[i], "ccdCodes": ["MG"]}})
    return {"name": name, "modelSeeds": [1], "dialect": "alphafold3", "version": 1,
            "sequences": seqs}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--format", choices=["server", "local"], default="server")
    ap.add_argument("--all", action="store_true",
                    help="every tier-A candidate instead of the KEEP shortlist")
    ap.add_argument("--queue", choices=sorted(QUEUES),
                    help=f"a named queue: {', '.join(sorted(QUEUES))}")
    ap.add_argument("--benchmark", default="", metavar="SYM,SYM",
                    help=f"positive controls to append: {', '.join(BENCHMARKS)}")
    ap.add_argument("--out", help="output filename stem")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(CAND).set_index("Symbol")
    keep = (df[df.tier == "A_submit"]
            .sort_values(["TDL", "Novelty"], ascending=[True, False]).index.tolist()
            if args.all else QUEUES[args.queue] if args.queue else KEEP)
    missing = [s for s in keep if s not in df.index]
    if missing:
        raise SystemExit(f"not in {CAND.name}: {missing}")
    off_tier = [s for s in keep if not df.loc[s, "tier"].startswith("A")]
    if off_tier:
        print(f"warning: not tier A: {off_tier}")

    bench = [b for b in args.benchmark.split(",") if b]
    unknown = [b for b in bench if b not in BENCHMARKS]
    if unknown:
        raise SystemExit(f"unknown benchmark(s): {unknown}; known: {list(BENCHMARKS)}")

    jobs, report = [], []
    for sym in keep + bench:
        is_bench = sym in bench
        if is_bench:
            acc, ref_pdb, why = BENCHMARKS[sym]
            j = json.loads((CACHE / f"{acc}.json").read_text())
            dom = next(f for f in j.get("features", [])
                       if f["type"] == "Domain"
                       and "kinase" in f.get("description", "").lower())
            act = [f["location"]["start"]["value"] for f in j.get("features", [])
                   if f["type"] == "Active site"]
            seq_full = j["sequence"]["value"]
            dfg = next((p for p in range(act[0], act[0] + 45)
                        if seq_full[p - 1] == "D" and seq_full[p:p + 2] == "FG"), None)
            r = pd.Series({"UniProt": acc, "TDL": "benchmark", "Novelty": None,
                           "length": j["sequence"]["length"],
                           "kd_start": dom["location"]["start"]["value"],
                           "kd_end": dom["location"]["end"]["value"],
                           "cat_loop_seq": seq_full[act[0] - 3:act[0]] if act else None,
                           "cat_loop": act[0] if act else None,
                           "DFG_seq": "DFG" if dfg else None, "DFG": dfg,
                           "ident_to_solved": 1.0, "closest_solved": f"self ({ref_pdb})"})
            r["kd_len"] = r.kd_end - r.kd_start + 1
        else:
            r = df.loc[sym]
            ref_pdb = why = None
        full = sequence(r.UniProt)
        assert len(full) == r.length, f"{sym}: length mismatch"
        st = max(1, int(r.kd_start) - PAD)
        en = min(len(full), int(r.kd_end) + PAD)

        variants = []
        if sym in CONSTRUCT_OVERRIDE:
            variants.append(CONSTRUCT_OVERRIDE[sym])
        elif r.length - r.kd_len > TRIM_IF_EXTRA:
            variants.append((st, en))
            if r.length <= BOTH_IF_UNDER:
                variants.append((1, len(full)))
        else:
            variants.append((1, len(full)))

        for a, b in variants:
            seq = full[a - 1:b]
            name = f"{sym}_{a}-{b}_ATP_Mg"
            # validation: the construct must be exactly that slice, standard residues
            assert seq == full[a - 1:b] and len(seq) == b - a + 1
            assert set(seq) <= set("ACDEFGHIKLMNPQRSTVWY"), f"{sym}: non-standard residue"
            jobs.append((name, seq))
            report.append({"Symbol": sym, "role": "benchmark" if is_bench else "target",
                           "ref_pdb": ref_pdb, "benchmark_note": why,
                           "TDL": r.TDL, "Novelty": r.Novelty,
                           "job": name, "aa": len(seq),
                           "construct": "trimmed" if (a, b) != (1, len(full)) else "full",
                           "kd": f"{int(r.kd_start)}-{int(r.kd_end)}",
                           "cat_loop": (f"{r.cat_loop_seq}{int(r.cat_loop)}"
                                        if pd.notna(r.cat_loop) else None),
                           "DFG": f"{r.DFG_seq}{int(r.DFG)}" if pd.notna(r.DFG) else None,
                           "ident_to_solved": r.ident_to_solved,
                           "closest_solved": r.closest_solved})

    stem = args.out or ("alphafold_server_jobs_tierA" if args.all
                        else f"alphafold_server_jobs_{args.queue}" if args.queue
                        else "alphafold_server_jobs_round2")
    names = [n for n, _ in jobs]
    assert len(names) == len(set(names)), "duplicate job names"

    if args.format == "server":
        p = OUT / f"{stem}.json"
        p.write_text(json.dumps([server_job(n, s) for n, s in jobs], indent=2))
        print(f"wrote {len(jobs)} jobs -> {p}")
    else:
        for n, s in jobs:
            (OUT / f"{n}.json").write_text(json.dumps(local_job(n, s), indent=2))
        print(f"wrote {len(jobs)} files -> {OUT}")

    rep = pd.DataFrame(report)
    rep.to_csv(ROOT / f"results/{stem.replace('alphafold_server_jobs', 'af3_jobs')}.csv",
               index=False)
    pd.set_option("display.width", 200)
    print(rep.to_string(index=False))
    print(f"\ntotal residues to fold: {rep.aa.sum()}")


if __name__ == "__main__":
    main()
