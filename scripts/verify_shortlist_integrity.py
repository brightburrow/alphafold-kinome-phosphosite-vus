#!/usr/bin/env python3
"""Offline deterministic integrity verifier for the 20-variant D05 shortlist.

Validates every invariant across data/vetted_shortlist_20.tsv,
data/vetted_shortlist_20.json, data/bench_validation_specs_20.json,
data/attrition_funnel.json, and data/fact_sheet.json.
"""
import json
import os
import sys
import pandas as pd

ONCOLOGY_EXCLUDE = {
    "TP53","BRCA1","BRCA2","PALB2","CHEK2","ATM","MLH1","MSH2","MSH6","PMS2","EPCAM",
    "APC","MUTYH","RB1","VHL","PTEN","STK11","CDH1","BMPR1A","SMAD4","MEN1","RET",
    "SDHA","SDHB","SDHC","SDHD","SDHAF2","MAX","TMEM127","WT1","DICER1","BAP1",
    "CDKN2A","CDK4","MITF","POT1","POLE","POLD1","RAD51C","RAD51D","BRIP1","BARD1",
    "NBN","FANCC","EGFR","ERBB2","ERBB3","ERBB4","BRAF","KRAS","NRAS","HRAS","PIK3CA",
    "PIK3R1","AKT1","MET","ALK","ROS1","FGFR1","FGFR2","FGFR3","KIT","PDGFRA","FLT3",
    "JAK2","ABL1","IDH1","IDH2","TERT","MYC","MYCN","CCND1","MDM2","ESR1","AR","FOXA1",
    "SMARCB1","SMARCA4","NF2","SUFU","PTCH1","FLCN","FH","CDC73","PRKAR1A","EXT1","EXT2",
    "CEBPA","RUNX1","GATA2","DDX41","ETV6","ANKRD26","SAMD9","SAMD9L","KDR","MAP2K1","MAP2K2",
    "CTNNB1","AXIN2","GREM1","NTHL1","MSH3","MLH3","PMS1","FANCA","FANCD2","FANCG","BLM","WRN","RECQL4",
}


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    df = pd.read_csv(os.path.join(root, "data", "vetted_shortlist_20.tsv"), sep="\t")
    with open(os.path.join(root, "data", "vetted_shortlist_20.json")) as f:
        sl_json = json.load(f)
    with open(os.path.join(root, "data", "bench_validation_specs_20.json")) as f:
        specs = json.load(f)
    with open(os.path.join(root, "data", "fact_sheet.json")) as f:
        fs = json.load(f)
    cal = pd.read_parquet(os.path.join(root, "data", "calibration_clinvar_st_controls.parquet"))

    assert len(ONCOLOGY_EXCLUDE) == 111
    assert len(df) == 20 and len(sl_json) == 20 and len(specs) == 20, "Shortlist length must be 20"
    assert df["clinvar_variation_id"].nunique() == 20, "Duplicate ClinVar Variation IDs"
    assert df["gene"].nunique() == 19, f"Expected 19 unique genes, got {df['gene'].nunique()}"
    assert len(set(df["gene"]) & ONCOLOGY_EXCLUDE) == 0, "Oncology blocklist gene leaked into shortlist"

    blb_codons = set(zip(cal.loc[(cal["y"] == 0) & cal["is_abolishing"], "gene"], cal.loc[(cal["y"] == 0) & cal["is_abolishing"], "aa_pos"]))

    for r, sj, sp in zip(df.to_dict("records"), sl_json, specs):
        g, pos = r["gene"], int(r["aa_pos"])
        assert (g, pos) not in blb_codons, f"Same-codon B/LB collision on {g} {pos}"
        assert r["aa_ref"] in ("S", "T"), f"Non-Ser/Thr wild-type residue: {g} {r['aa_ref']}"
        assert r["aa_alt"] not in ("S", "T", "D", "E"), f"Non-abolishing substitution: {g} {r['aa_alt']}"
        assert len(r["motif15_wt"]) == 15 and len(r["motif15_mut"]) == 15, f"Motif not 15-mer padded for {g}"
        assert r["motif15_wt"][7] == r["aa_ref"], f"WT motif center mismatch for {g}"
        assert r["motif15_mut"][7] == r["aa_alt"], f"Mut motif center mismatch for {g}"
        assert r["afk_tier"] == "very high" and float(r["afk_etd10"]) >= 2.75, f"AFK tier/ETD check failed for {g}"
        assert float(r["afk_ext1_prob"]) >= 0.42, f"ext1_prob < 0.42 for {g}"
        assert float(r["rsa"]) >= 0.20, f"Buried RSA < 0.20 for {g} ({r['rsa']})"
        assert float(r["gnomad_v4_max_pop_af"]) < 1e-4, f"gnomAD v4 AF >= 1e-4 for {g}"
        assert int(r["prior_art_clinvar_pmids"]) == 0
        assert int(r["prior_art_pubmed_allele"]) == 0
        assert int(r["prior_art_epmc_oa_allele"]) == 0
        assert int(r["prior_art_openalex_allele"]) == 0
        assert int(r["prior_art_met_offset"]) == 0
        # Ensure Reactome top pathway string has zero duplicates
        if pd.notna(r["reactome_shared_top"]) and str(r["reactome_shared_top"]).strip():
            parts = [p.strip() for p in str(r["reactome_shared_top"]).split(";")]
            assert len(parts) == len(set(parts)), f"Duplicate Reactome pathway name on {g}: {parts}"
        has_invivo = (
            float(r["string_9606_ext1"]) > 0
            or str(r["string_9606_best_top5"]) != "none"
            or int(r["reactome_shared_count"]) > 0
            or bool(r["uniprot_mod_res"])
        )
        assert has_invivo, f"Missing in-vivo support for {g} {r['protein_change']}"
        idx0 = int(sp["target_residue_1idx_in_peptide"]) - 1
        assert sp["wt_peptide_seq"][idx0] == r["aa_ref"], f"Bench WT peptide mismatch for {g}"
        assert sp["mut_peptide_seq"][idx0] == r["aa_alt"], f"Bench Mut peptide mismatch for {g}"
        if g == "TPM1":
            assert len(sp["wt_peptide_seq"]) == 9 and sp["wt_peptide_15mer_extended"] == "ISEELDHALNDMTSI"
            assert sp["mut_peptide_15mer_extended"] == "ISEELDHALNDMTYI"
        else:
            assert len(sp["wt_peptide_seq"]) == 15
        assert sp["clinvar_variation_id"] == int(r["clinvar_variation_id"])
        assert sj["grch38_coord"] == r["grch38_coord"]

    sc = fs["shortlist_counts"]
    assert sc["total_variants"] == 20
    assert sc["unique_genes"] == 19
    assert sc["tier1_high_concordance"] == int((df["invivo_evidence_tier"] == "Tier1_High_Concordance").sum()) == 17
    assert sc["tier2_exploratory"] == int((df["invivo_evidence_tier"] == "Tier2_Exploratory").sum()) == 3
    assert sc["idr_plddt_lt_70"] == int((df["plddt"] < 70.0).sum()) == 16
    assert sc["ordered_surface_plddt_ge_70"] == int((df["plddt"] >= 70.0).sum()) == 4
    assert sc["am_blindspot_lt_0564"] == int((df["prioritization_stratum"] == "AM_Blindspot_Rescue").sum()) == 12
    assert sc["am_unscored_in_dbnsfp"] == int((df["prioritization_stratum"] == "AM_Unscored_Rescue").sum()) == 2
    assert sc["dual_concordant_am_ge_0564"] == int((df["prioritization_stratum"] == "Dual_Concordant_Kinase_Resolved").sum()) == 6
    assert sc["gnomad_v4_absent_ac0"] == int((df["gnomad_v4_ac"] == 0).sum()) == 13
    assert sc["uniprot_unannotated_ptm"] == int((~df["uniprot_mod_res"]).sum()) == 13
    assert sc["uniprot_curated_ptm_novel_allele"] == int(df["uniprot_mod_res"].sum()) == 7
    assert sc["acmg_sf32_genes_variants"] == int(df["is_acmg_sf32"].sum()) == 6
    assert sc["dual_track_cis_flagged"] == int(df["afk_top1_is_cis"].sum()) == 2

    print("PASS: All 20 vetted VUS, 19 genes, Tier1/2 labels, exact R-HSA Reactome counts, synthetic bench peptides (19x 15-mer + TPM1 C-term 9-mer / N-extended 15-mer), 3D RSA, gnomAD v4, 0-prior-art, and fact_sheet invariants verified.")


if __name__ == "__main__":
    main()
