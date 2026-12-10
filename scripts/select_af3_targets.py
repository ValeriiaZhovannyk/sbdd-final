"""Step 3 of target selection: turn the catalytic check into a ranked AF3 job list.

Adds three things the earlier steps were missing:

1. **Relaxed motif rescan.** The notebook scan searches each motif in a tight
   window after the previous one (`within=40`), which false-negatives kinases
   with insertions. Here every motif is searched across the whole kinase domain
   and scored by whether it lands on UniProt's annotated Active site / ATP
   Binding site. That rescues MOS, UHMK1, STYK1 and SBK2.

2. **Structural redundancy.** "No PDB entry" is not the same as "no usable
   template". Each candidate's kinase domain is aligned against every human
   protein kinase that does have a PDB entry; `ident_to_solved` is the identity
   to the closest one. A retrogene at 99% identity to a solved kinase is not an
   unsolved target - AF3 would just rebuild the known fold.

3. **Tiering** into submit / redundant / likely-pseudokinase.

Output: results/af3_candidates.csv
"""
import json
import re
from pathlib import Path

import pandas as pd
import requests
from Bio import Align

ROOT = Path(__file__).resolve().parents[1]
DOM_CSV = ROOT / "results/pdb_kinase_domain_check.csv"
OUT_CSV = ROOT / "results/af3_candidates.csv"
CACHE = ROOT / "data/raw/uniprot_json"
REF_FASTA = CACHE / "_human_kinases_with_pdb.fasta"

MAX_IDENT = 0.60   # above this, a solved homologue already answers the question
MAX_KD_LEN = 400   # kinase domain length; the AF3 construct is the domain + padding

# The catalytic loop is NOT reliably "HRD". Real variants in this candidate set
# include HGD, HLD (MOS), HSD (AATK, LMTK2), YRD and DWG-type DFG replacements, so
# the middle residue is left free and UniProt's annotated Asp is trusted over the
# regex whenever the entry has been curated.
P_GLOOP = r"G.G..[GASV]"
P_VAIK = r"[VAILMYFCT]A[VILMACKG]K"
P_CATLOOP = r"[HYFWCNRKQ].D"
P_DFG = r"D[FLYWMIVC][GNASEKQD]"
P_APE = r"[AS][PLSVIA]E"

HRD_DFG_MIN, HRD_DFG_MAX = 10, 45   # Asp(catalytic loop) -> Asp(DFG) spacing
GLOOP_HRD_MIN = 60                  # G-loop sits well upstream of the catalytic loop
VAIK_HRD_MIN = 50                   # beta3 Lys likewise; guards against a Lys in the
                                    # catalytic loop itself being mistaken for it

session = requests.Session()


def uniprot(acc: str) -> dict:
    p = CACHE / f"{acc}.json"
    if not p.exists():
        r = session.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=60)
        r.raise_for_status()
        p.write_text(r.text)
    return json.loads(p.read_text())


def annotations(j: dict) -> tuple[list[int], list[int]]:
    feats = j.get("features", [])
    pos = lambda f: f["location"]["start"]["value"]
    active = [pos(f) for f in feats if f["type"] == "Active site"]
    atp = [pos(f) for f in feats if f["type"] == "Binding site"
           and "ATP" in f.get("ligand", {}).get("name", "")]
    return active, atp


def rescan(seq: str, st: int, en: int, active: list[int], atp: list[int]) -> dict:
    """Locate the catalytic machinery in the kinase domain.

    The catalytic-loop Asp is the anchor: taken from UniProt's Active site when the
    entry is curated, otherwise from the motif pattern, and in either case it only
    counts if a DFG-type Asp follows it at a plausible distance. Everything else is
    positioned relative to it.
    """
    sub = seq[st - 1:en]
    find = lambda pat, off=0: [st + m.start() + off for m in re.finditer(pat, sub)]

    dfg_all = find(P_DFG)
    curated = bool(active)

    def dfg_after(d):
        """The metal-binding Asp downstream of the catalytic loop.

        Taking the first pattern hit is wrong when a decoy sits between the
        catalytic loop and the real motif: PDIK1L has DLE181 before its textbook
        VA-DFG-LSK at 190, and the AF3 model shows Asp190, not Asp181, is the one
        that coordinates Mg2+. So prefer a literal DFG when the window has one.
        """
        ok = [x for x in dfg_all if HRD_DFG_MIN <= x - d <= HRD_DFG_MAX]
        if not ok:
            return None
        exact = [x for x in ok if seq[x - 1:x + 2] == "DFG"]
        return exact[0] if exact else ok[0]

    # catalytic-loop Asp
    cands = [a for a in active if st <= a <= en] if curated else find(P_CATLOOP, 2)
    paired = [(d, dfg_after(d)) for d in cands]
    paired = [p for p in paired if p[1] is not None] or paired
    cat_d, dfg_d = paired[0] if paired else (None, None)

    # ATP lysine: prefer an annotated binding-site residue that is in a VAIK-like
    # context and upstream of the catalytic loop; else fall back to the pattern
    vaik_all = find(P_VAIK, 3)
    lys = None
    if cat_d is not None:
        ann = [a for a in atp if a in vaik_all and a < cat_d - VAIK_HRD_MIN]
        up = [v for v in vaik_all if v < cat_d - VAIK_HRD_MIN]
        lys = ann[0] if ann else (up[-1] if up else None)
    elif vaik_all:
        lys = vaik_all[0]

    gl = [g for g in find(P_GLOOP) if cat_d is None or g < cat_d - GLOOP_HRD_MIN]
    ape = [a for a in find(P_APE, 2) if dfg_d is not None and a > dfg_d] if dfg_d else []

    return {
        "curated": curated,
        "Gloop": gl[0] if gl else None,
        "VAIK": lys,
        "cat_loop": cat_d,
        "cat_loop_seq": seq[cat_d - 3:cat_d] if cat_d else None,
        "DFG": dfg_d,
        "DFG_seq": seq[dfg_d - 1:dfg_d + 2] if dfg_d else None,
        "APE": ape[0] if ape else None,
        "cat_loop_annotated": bool(cat_d and cat_d in active),
        "VAIK_on_atp": bool(lys and lys in atp),
    }


def reference_kinases() -> dict[str, str]:
    """Human reviewed protein kinases that have at least one PDB entry."""
    if not REF_FASTA.exists():
        q = ("(taxonomy_id:9606) AND (reviewed:true) AND (database:pdb) AND "
             "((keyword:KW-0723) OR (keyword:KW-0829))")
        r = session.get("https://rest.uniprot.org/uniprotkb/stream",
                        params={"query": q, "format": "fasta"}, timeout=300)
        r.raise_for_status()
        REF_FASTA.write_text(r.text)
    refs = {}
    for blk in REF_FASTA.read_text().split(">")[1:]:
        head, *rest = blk.split("\n")
        refs[head.split("|")[2].split()[0]] = "".join(rest)
    return refs


def main():
    dom = pd.read_csv(DOM_CSV)
    cand = dom[(dom.is_protein_kinase == True) & (dom.kd_structure == False)
               & dom.kinase_domains.notna()].copy()

    refs = reference_kinases()
    aligner = Align.PairwiseAligner(scoring="blastp")
    aligner.mode = "local"

    rows = []
    for _, c in cand.iterrows():
        dstr = c.kinase_domains.split(";")[0]
        if ":" not in dstr:
            continue
        st, en = (int(x) for x in dstr.split(":")[1].split("-"))
        j = uniprot(c.UniProt)
        seq = j["sequence"]["value"]
        active, atp = annotations(j)
        m = rescan(seq, st, en, active, atp)

        kd = seq[st - 1:en]
        best = []
        for name, rseq in refs.items():
            if name.split("_")[0] == c.Symbol:
                continue
            a = aligner.align(kd, rseq)[0]
            best.append((sum(x == y for x, y in zip(a[0], a[1])) / len(kd), name.split("_")[0]))
        best.sort(reverse=True)

        rows.append({
            "Symbol": c.Symbol, "UniProt": c.UniProt, "TDL": c["Target Development Level"],
            "Novelty": c.Novelty, "length": c.length, "kd_start": st, "kd_end": en,
            "kd_len": en - st + 1,
            "active_site": active, "atp_site": atp, **m,
            "n_motifs": sum(m[k] is not None
                            for k in ("Gloop", "VAIK", "cat_loop", "DFG", "APE")),
            "ident_to_solved": round(best[0][0], 3), "closest_solved": best[0][1],
            "n_pdb_other_domains": c.n_pdb,
        })

    df = pd.DataFrame(rows)
    # An intact ATP site needs the catalytic-loop Asp, a DFG-type Asp behind it and
    # a nucleotide-positioning Lys or G-loop. Curated entries must agree with the
    # annotation; uncurated ones (common for Tdark) are judged on motifs alone.
    core = df.cat_loop.notna() & df.DFG.notna() & (df.VAIK.notna() | df.Gloop.notna())
    df["catalytic"] = core & (df.cat_loop_annotated | ~df.curated)

    def tier(r):
        if not r.catalytic:
            return "C_degenerate_atp_site" if r.curated else "C_uncurated_no_motifs"
        if r.ident_to_solved > MAX_IDENT:
            return "B_redundant_with_solved_homologue"
        if r.kd_len > MAX_KD_LEN:
            return "B_domain_too_large"
        return "A_submit"

    df["tier"] = df.apply(tier, axis=1)
    df = df.sort_values(["tier", "TDL", "Novelty"], ascending=[True, True, False])
    df.to_csv(OUT_CSV, index=False)

    pd.set_option("display.width", 240)
    pd.set_option("display.max_rows", 200)
    cols = ["Symbol", "TDL", "Novelty", "kd_start", "kd_end", "kd_len", "curated",
            "Gloop", "VAIK", "cat_loop", "cat_loop_seq", "DFG", "DFG_seq", "APE",
            "cat_loop_annotated", "VAIK_on_atp", "ident_to_solved", "closest_solved"]
    for t, g in df.groupby("tier"):
        print(f"\n=== {t}  (n={len(g)}) ===")
        print(g[cols].to_string(index=False))
    print(f"\nSaved {OUT_CSV}")


if __name__ == "__main__":
    main()
