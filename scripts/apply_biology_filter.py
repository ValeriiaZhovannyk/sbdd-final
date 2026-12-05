"""Stage 5: biology triage of the 26 tier-A kinases, per biology-filter.md.

This is a MANUAL curation, not a computation. The table below is the record of it:
each kinase is assigned a tier against the criteria in biology-filter.md, in order
(therapeutic directionality -> catalytic/ATP-pocket dependency -> strength of
disease evidence -> safety and essentiality -> selectivity and whitespace).

Evidence sources are named per row. Claims marked "uncertain" could not be
confirmed and are held rather than guessed, per the anti-hallucination rule.

Deduplicated by gene Symbol, then the decision is carried back to the construct
level, so trimmed/full pairs inherit their gene's tier.

Output: results/af3_jobs_biology_filtered.csv
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
JOBS = ROOT / "results/af3_jobs_tierA.csv"
OUT = ROOT / "results/af3_jobs_biology_filtered.csv"

# Symbol: (tier, area, directionality, catalytic dependency, flag, verdict)
TRIAGE = {
    # ---- Tier 1: advance to AF3 -------------------------------------------
    "TSSK6": (1, "Male contraception (non-hormonal)", "GoF-equivalent (inhibition is the goal)",
              "Confirmed", "Testis-restricted expression; no disease-state safety burden",
              "KO males sterile and sperm cannot fuse with egg in vitro; canonical HRD/DFG; "
              "tissue-restricted so the therapeutic window is intrinsic"),
    "CDK20": (1, "Hepatocellular carcinoma", "GoF (overexpression/hyperactivation)",
              "Confirmed", "46.7% identity to CDK3; CDK-family selectivity must be designed for",
              "Lentiviral knockdown prevented DEN-induced tumorigenesis in vivo and CCRK-EZH2 "
              "hyperactivation tracks with recurrence and poor survival; canonical motifs"),

    # ---- Tier 2: conditional / hold ---------------------------------------
    "TSSK4": (2, "Male contraception (non-hormonal)", "GoF-equivalent",
              "Confirmed", "KO is only subfertile, not sterile; APE motif not located",
              "Same tissue-restricted logic as TSSK6 but a weaker KO phenotype (~half the "
              "pups of wild-type littermates), so it is the backup, not the lead"),
    "NEK11": (2, "Oncology - checkpoint abrogation / chemosensitization", "Inhibition (checkpoint abrogation)",
              "Confirmed", "Chemosensitization is proposed, not demonstrated",
              "CHK1 -> NEK11 -> CDC25A degradation is established by shRNA screen and direct "
              "substrate work, but no study yet shows NEK11 inhibition sensitizes tumours"),
    "UHMK1": (2, "Oncology (gastric, colorectal)", "GoF (promotes proliferation via p27 export)",
              "Likely", "HAD catalytic loop - verify ATP/Mg geometry in AF3",
              "p27 Ser10 phosphorylation and nuclear export is solid mechanism, and there are "
              "gastric/CRC progression reports, but no in vivo tumour study on the p27 axis"),
    "NEK3": (2, "Breast cancer (motility/invasion)", "GoF (prolactin receptor signalling)",
             "Likely", "56.7% identity to NEK1", "Prolactin-NEK3-VAV2 motility axis in breast "
             "cancer cells is functional but cell-line level only; paralog selectivity risk"),
    "TESK1": (2, "Oncology (actin/cofilin axis)", "Unclear",
              "Likely", "Broadly expressed despite the name; cofilin axis is pleiotropic",
              "Phosphorylates cofilin like LIMK, so the biochemistry is clear, but no disease "
              "model ties TESK1 catalytic activity to a phenotype worth treating"),
    "PSKH1": (2, "Uncertain", "Unclear", "Likely", "Thin functional evidence",
              "Golgi-localised CaMK-family kinase with autophosphorylation and splicing-factor "
              "links; no credible disease-directionality evidence either way"),
    "MOK": (2, "Uncertain (ciliopathy-adjacent)", "Unclear", "Likely", "Thin functional evidence",
            "Ciliary kinase of the MAK/ICK family regulating cilium length; no disease model "
            "establishing that inhibition is therapeutic"),
    "MOS": (2, "Female germ cell / contraception", "LoF in human disease",
            "Confirmed", "Human variants cause oocyte maturation failure (LoF)",
            "Catalytically solid MAP3K restricted to germ cells, but every human association is "
            "loss-of-function; only a contraceptive rationale survives, and that is unproven"),
    "LMTK2": (2, "Prostate cancer (GWAS), male fertility", "Unclear",
              "Likely", "DLN in place of DFG; prostate link is GWAS-only",
              "Documented kinase activity against PP1C and CFTR, but the DLN motif needs AF3 "
              "Mg2+ geometry confirmation and the cancer link is a risk locus, not a driver"),
    "NIM1K": (2, "Uncertain - breast cancer predisposition?", "Unclear",
              "Confirmed", "Uncertain - requires manual verification in Open Targets / OMIM / PubMed",
              "Canonical motifs and a clean ATP site, but I could not confirm the reported "
              "breast-cancer variant association; if it is loss-of-function it fails gate 1"),
    "PDIK1L": (2, "None known (Tdark)", "Unclear", "Confirmed",
               "Insufficient evidence - Tdark whitespace",
               "Best structural whitespace in the set (27.8% to STK33) with canonical HRD and a "
               "clean ATP site, but no functional disease evidence exists; held, not fabricated"),
    "SBK2": (2, "None known (Tdark)", "Unclear", "Confirmed",
             "Insufficient evidence - Tdark whitespace",
             "Highest-confidence apo model in the set (ATP-site pLDDT 93.5) and YRD/DFG intact, "
             "but no disease biology published; held per the Tdark rule"),
    "NRK": (2, "None known (Tdark)", "Unclear", "Confirmed",
            "Insufficient evidence; 59.5% identity to MINK1",
            "Placenta-restricted GCK-family kinase; sparse literature and borderline paralog "
            "identity, so neither whitespace nor validation is compelling"),

    # ---- Tier 3: drop ------------------------------------------------------
    "MATK": (3, "Oncology", "Wrong direction - negative regulator",
             "Confirmed", "Gate 1: inhibiting it would de-repress SRC-family signalling",
             "CSK-family kinase whose function is to phosphorylate and inactivate Src-family "
             "kinases; an ATP-site inhibitor would promote, not block, oncogenic signalling"),
    "AMHR2": (3, "Ovarian cancer, PMDS", "LoF / requires agonism",
              "Confirmed", "Gates 1 and 2: LoF Mendelian disease; antibody/ADC modality",
              "AMH-AMHR2 signalling suppresses tumour growth, so the rationale needs receptor "
              "activation; human LoF causes persistent Mullerian duct syndrome"),
    "TRIO": (3, "Uveal melanoma", "GoF but wrong domain",
             "Kinase-Independent", "Gate 2: the driver is the RhoGEF domain",
             "The oncogenic function is GEF-mediated Rho activation; the C-terminal kinase "
             "domain has no established disease role, and gate 2 names this case explicitly"),
    "KALRN": (3, "Neuropsychiatric (GWAS)", "Unclear",
              "Kinase-Independent", "Gates 2 and 3: separate domain plus GWAS-only",
              "Same RhoGEF architecture as TRIO with an unstudied kinase domain; associations "
              "are GWAS loci with no catalytic-dependency evidence"),
    "ANKK1": (3, "Addiction/dopamine (GWAS)", "Unclear",
              "Uncertain", "Gate 3: textbook GWAS bystander",
              "Its entire profile rests on the Taq1A polymorphism, which lies in ANKK1 but acts "
              "on neighbouring DRD2 - exactly the bystander case the criteria reject"),
    "STK36": (3, "Hedgehog-driven tumours, PCD", "LoF in human disease",
              "Kinase-Independent", "Gates 1 and 2: LoF ciliopathy; GLI2 role not catalytic",
              "Homozygous LoF causes primary ciliary dyskinesia (CILD46), and GLI2 activation "
              "requires an STK36 function reported to be independent of catalytic activity"),
    "MYO3A": (3, "Nonsyndromic deafness DFNB30", "LoF in human disease",
              "Kinase-Independent", "Gate 4: sensorineural deafness is a named exclusion",
              "Motor/scaffold protein of hair-cell stereocilia; human LoF causes deafness, which "
              "the safety gate lists explicitly as irreversible vital-organ toxicity"),
    "SPEG": (3, "Centronuclear myopathy, DCM", "LoF in human disease",
             "Confirmed", "Gate 4: skeletal muscle and cardiac LoF phenotype",
             "Recessive LoF causes centronuclear myopathy with dilated cardiomyopathy; systemic "
             "inhibition targets the same vital tissues"),
    "OBSCN": (3, "Cardiomyopathy; breast cancer (truncations)", "LoF / tumour-suppressor-like",
              "Pseudokinase", "Gates 1, 2 and 4: DIK motif, LoF cardiomyopathy, 7968 aa",
              "Truncating variants are the cancer-associated events, pointing to loss not gain; "
              "the DIK motif is degenerate and the giant chain makes the construct speculative"),
    "MAP3K4": (3, "Oncology (context-dependent)", "Unclear / context-dependent",
               "Confirmed", "Gates 1 and 4: p38 arm is often tumour-suppressive; KO exencephaly",
               "Directionality is genuinely ambiguous - MEKK4-p38 signalling suppresses tumours "
               "in several contexts - and the KO causes severe neural tube defects"),
    "PKDCC": (3, "Skeletal dysplasia", "LoF in human disease",
              "Likely", "Gate 1: associations are exclusively loss-of-function",
              "Most structurally distinct candidate in the whole set (14.9% identity), which is a "
              "real loss, but it is a secreted ECM kinase whose only human phenotype is LoF "
              "rhizomelic limb shortening"),
}

TIER_LABEL = {1: "1_advance_to_af3", 2: "2_conditional_hold", 3: "3_drop"}
COLS = ["bio_tier", "disease_area", "directionality", "catalytic_dependency",
        "safety_selectivity_flag", "verdict"]


def main():
    jobs = pd.read_csv(JOBS)
    missing = sorted(set(jobs.Symbol) - set(TRIAGE))
    extra = sorted(set(TRIAGE) - set(jobs.Symbol))
    if missing or extra:
        raise SystemExit(f"triage/jobs mismatch - missing: {missing}, extra: {extra}")

    tri = pd.DataFrame.from_dict(TRIAGE, orient="index", columns=COLS)
    tri.index.name = "Symbol"
    out = jobs.merge(tri.reset_index(), on="Symbol", how="left")
    out["bio_tier_label"] = out.bio_tier.map(TIER_LABEL)
    out["keep_for_af3"] = out.bio_tier <= 2
    out = out.sort_values(["bio_tier", "TDL", "Novelty"], ascending=[True, True, False])
    out.to_csv(OUT, index=False)

    genes = out.drop_duplicates("Symbol")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 46)
    for t in (1, 2, 3):
        g = genes[genes.bio_tier == t]
        print(f"\n=== Tier {t}: {TIER_LABEL[t]}  ({len(g)} genes, "
              f"{(out.bio_tier == t).sum()} jobs) ===")
        print(g[["Symbol", "TDL", "Novelty", "disease_area", "directionality",
                 "catalytic_dependency", "ident_to_solved"]].to_string(index=False))

    print(f"\ngenes: {len(genes)}  kept (tier 1-2): {genes.keep_for_af3.sum()}"
          f"  jobs kept: {out.keep_for_af3.sum()} of {len(out)}")
    print(f"Saved {OUT}")


if __name__ == "__main__":
    main()
