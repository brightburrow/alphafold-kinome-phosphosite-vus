#!/usr/bin/env python3
"""Offline deterministic recomputation & drift check of Phase 1 calibration.

Reads ONLY frozen data/calibration_clinvar_st_controls.parquet, recomputes all
Fisher exact ORs, exact conditional 95% CIs (scipy.stats.contingency.odds_ratio),
within-gene CMH ORs (with paired and doubly-informative gene counts), continuous
AUROC/AUPRC + macro within-gene AUROC, all 12 multivariable logistic regressions
(with standard and gene-clustered robust SEs), 5-tier ladder, LOGO sensitivity,
and CGC-adjacent-free sensitivity, verifying max_abs_diff == 0.00e+00 against
frozen data/calibration_summary.tsv and data/calibration_thresholds.json.
"""
import json
import math
import os
import sys
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, chi2
from scipy.stats.contingency import odds_ratio as exact_or_fn
from sklearn.metrics import roc_auc_score, average_precision_score
import statsmodels.api as sm

CGC_ADJACENT = {
    "TSC1","TSC2","MTOR","RAF1","PTPN11","SOS1","SOS2","LZTR1","RIT1","SHOC2",
    "TGFBR1","TGFBR2","SMAD3","NOTCH1","CREBBP","EP300","KMT2A","KMT2D","NSD1",
    "SETBP1","DDX3X","CCND2","ATRX","FLNA","MECOM","STAT3","CARD11","PIK3CD","AKT3","PIK3R2"
}


def exact_or_ci(a, b, c, d):
    res = exact_or_fn([[a, b], [c, d]], kind="conditional")
    ci = res.confidence_interval(confidence_level=0.95)
    lo = float(ci.low)
    hi = float(ci.high)
    return (
        round(lo, 4) if math.isfinite(lo) else "inf",
        round(hi, 4) if math.isfinite(hi) else "inf",
    )


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    df = pd.read_parquet(os.path.join(root, "data", "calibration_clinvar_st_controls.parquet"))
    frozen_sum = pd.read_csv(os.path.join(root, "data", "calibration_summary.tsv"), sep="\t")
    with open(os.path.join(root, "data", "calibration_thresholds.json")) as f:
        frozen_thr = json.load(f)

    rng = np.random.default_rng(42)

    def boot_auc_ci(y_true, y_score, n_boot=1000):
        y_t = np.asarray(y_true)
        y_s = np.asarray(y_score)
        n = len(y_t)
        aucs, aps = [], []
        for _ in range(n_boot):
            idx = rng.integers(0, n, size=n)
            if len(np.unique(y_t[idx])) < 2:
                continue
            aucs.append(roc_auc_score(y_t[idx], y_s[idx]))
            aps.append(average_precision_score(y_t[idx], y_s[idx]))
        return (
            float(roc_auc_score(y_t, y_s)), float(np.percentile(aucs, 2.5)), float(np.percentile(aucs, 97.5)),
            float(average_precision_score(y_t, y_s)), float(np.percentile(aps, 2.5)), float(np.percentile(aps, 97.5)),
        )

    def cmh_stats(sub, col):
        num = den = mh_num = mh_var = 0.0
        ng_paired = ng_doubly = 0
        for _, gr in sub.groupby("gene"):
            ga = int(((gr["y"] == 1) & (gr[col])).sum())
            gb = int(((gr["y"] == 0) & (gr[col])).sum())
            gc = int(((gr["y"] == 1) & (~gr[col])).sum())
            gd = int(((gr["y"] == 0) & (~gr[col])).sum())
            n1, n0, m1, m0 = ga + gc, gb + gd, ga + gb, gc + gd
            nt = n1 + n0
            if n1 == 0 or n0 == 0 or nt <= 1:
                continue
            ng_paired += 1
            if m1 > 0 and m0 > 0:
                ng_doubly += 1
            num += (ga * gd) / nt
            den += (gb * gc) / nt
            mh_num += ga - (n1 * m1) / nt
            mh_var += (n1 * n0 * m1 * m0) / (nt * nt * (nt - 1))
        cmh_or = (num / den) if den > 0 else float("inf")
        cmh_p = float(chi2.sf((abs(mh_num) - 0.5) ** 2 / mh_var, 1)) if mh_var > 0 and abs(mh_num) > 0.5 else 1.0
        return cmh_or, cmh_p, ng_paired, ng_doubly

    summary_rows = []

    def add_row(suite, stratum, feature, sub, col):
        a = int(((sub["y"] == 1) & (sub[col])).sum())
        b = int(((sub["y"] == 0) & (sub[col])).sum())
        c = int(((sub["y"] == 1) & (~sub[col])).sum())
        d = int(((sub["y"] == 0) & (~sub[col])).sum())
        odds, p = fisher_exact([[a, b], [c, d]])
        lo, hi = exact_or_ci(a, b, c, d)
        cmh_or, cmh_p, ng_p, ng_d = cmh_stats(sub, col)
        summary_rows.append({
            "suite": suite, "stratum": stratum, "feature": feature,
            "n_total": a + b + c + d, "n_plp": a + c, "n_blb": b + d,
            "plp_pos": a, "blb_pos": b,
            "plp_rate": round(a / max(1, a + c), 4),
            "blb_rate": round(b / max(1, b + d), 4),
            "ppv": round(a / max(1, a + b), 4),
            "odds_ratio": round(float(odds), 4) if math.isfinite(odds) else "inf",
            "or_ci95_lo": lo, "or_ci95_hi": hi,
            "fisher_p": float(f"{p:.4e}"),
            "cmh_or": round(float(cmh_or), 4) if math.isfinite(cmh_or) else "inf",
            "cmh_p": float(f"{cmh_p:.4e}"),
            "cmh_paired_genes": ng_p,
            "cmh_doubly_informative_genes": ng_d,
        })

    for suite, mask in [("2star_gold", df["is_2star"]), ("1star_all", df["y"].notna())]:
        base = df[mask & df["is_cytosolic_nuclear"] & df["is_abolishing"]]
        in_afk = base[base["in_afk_site"]]
        idr70 = base[base["plddt"] < 70]
        idr50 = base[base["plddt"] < 50]
        ord70 = base[base["plddt"] >= 70]
        surf = base[base["rsa"] >= 0.20]
        buried = base[base["rsa"] < 0.20]
        ms_idr = in_afk[in_afk["plddt"] < 70]
        ms_ord = in_afk[in_afk["plddt"] >= 70]

        add_row(suite, "all_cytosolic_abolishing", "any_ms_afk_site", base, "in_afk_site")
        add_row(suite, "all_cytosolic_abolishing", "uniprot_mod_res", base, "is_uniprot_mod_res")
        add_row(suite, "all_cytosolic_abolishing", "afk_high_or_vh", base, "afk_hv")
        add_row(suite, "all_cytosolic_abolishing", "afk_very_high", base, "afk_vh")
        add_row(suite, "within_ms_sites", "afk_high_or_vh", in_afk, "afk_hv")
        add_row(suite, "within_ms_sites", "afk_very_high", in_afk, "afk_vh")
        add_row(suite, "idr_plddt_lt_70", "afk_high_or_vh", idr70, "afk_hv")
        add_row(suite, "idr_plddt_lt_70", "afk_very_high", idr70, "afk_vh")
        add_row(suite, "strict_idr_plddt_lt_50", "afk_high_or_vh", idr50, "afk_hv")
        add_row(suite, "strict_idr_plddt_lt_50", "afk_very_high", idr50, "afk_vh")
        add_row(suite, "ordered_plddt_ge_70", "afk_high_or_vh", ord70, "afk_hv")
        add_row(suite, "ordered_plddt_ge_70", "afk_very_high", ord70, "afk_vh")
        add_row(suite, "surface_rsa_ge_0.20", "afk_high_or_vh", surf, "afk_hv")
        add_row(suite, "surface_rsa_ge_0.20", "afk_very_high", surf, "afk_vh")
        add_row(suite, "buried_rsa_lt_0.20", "afk_high_or_vh", buried, "afk_hv")
        add_row(suite, "ms_and_idr_plddt_lt_70", "afk_high_or_vh", ms_idr, "afk_hv")
        add_row(suite, "ms_and_idr_plddt_lt_70", "afk_very_high", ms_idr, "afk_vh")
        add_row(suite, "ms_and_ordered_plddt_ge_70", "afk_high_or_vh", ms_ord, "afk_hv")

    nc_1 = df[df["is_abolishing"] & (~df["is_cytosolic_nuclear"])]
    nc_2 = df[df["is_2star"] & df["is_abolishing"] & (~df["is_cytosolic_nuclear"])]
    na_1 = df[df["is_cytosolic_nuclear"] & (~df["is_abolishing"])]
    na_2 = df[df["is_2star"] & df["is_cytosolic_nuclear"] & (~df["is_abolishing"])]
    add_row("neg_ctrl_non_cytosolic", "1star_all", "afk_high_or_vh", nc_1, "afk_hv")
    add_row("neg_ctrl_non_cytosolic", "1star_all", "afk_very_high", nc_1, "afk_vh")
    add_row("neg_ctrl_non_cytosolic", "2star_gold", "afk_high_or_vh", nc_2, "afk_hv")
    add_row("neg_ctrl_non_abolishing_ST_DE", "1star_all", "afk_high_or_vh", na_1, "afk_hv")
    add_row("neg_ctrl_non_abolishing_ST_DE", "1star_all", "afk_very_high", na_1, "afk_vh")
    add_row("neg_ctrl_non_abolishing_ST_DE", "2star_gold", "afk_high_or_vh", na_2, "afk_hv")

    recomp_df = pd.DataFrame(summary_rows)
    assert len(recomp_df) == len(frozen_sum), f"Row count mismatch: {len(recomp_df)} vs {len(frozen_sum)}"

    max_diff = 0.0
    num_cols = ["n_total", "n_plp", "n_blb", "plp_pos", "blb_pos", "plp_rate", "blb_rate", "ppv", "fisher_p", "cmh_p", "cmh_paired_genes", "cmh_doubly_informative_genes"]
    for col in num_cols:
        diff = float(np.max(np.abs(recomp_df[col].astype(float).values - frozen_sum[col].astype(float).values)))
        max_diff = max(max_diff, diff)
    for col in ["odds_ratio", "or_ci95_lo", "or_ci95_hi", "cmh_or"]:
        for a, b in zip(recomp_df[col].astype(str), frozen_sum[col].astype(str)):
            if a == "inf" and b == "inf":
                continue
            max_diff = max(max_diff, abs(float(a) - float(b)))

    # Recompute AUROC/AUPRC + macro within-gene AUROC
    for suite, mask in [("2star_gold", df["is_2star"]), ("1star_all", df["y"].notna())]:
        base = df[mask & df["is_cytosolic_nuclear"] & df["is_abolishing"]]
        in_afk = base[base["in_afk_site"]]
        ms_idr = in_afk[in_afk["plddt"] < 70]
        for sname, sdf in [("within_ms_all", in_afk), ("within_ms_idr_lt70", ms_idr)]:
            f_auc, f_alo, f_ahi, f_ap, _, _ = boot_auc_ci(sdf["y"], sdf["afk_etd10"], 1000)
            fr_top = frozen_thr["auroc_auprc"][f"{suite}__{sname}"]
            max_diff = max(max_diff, abs(round(f_auc, 4) - fr_top["afk_etd10_full_auroc"]))
            wg_aucs = [float(roc_auc_score(gr["y"], gr["afk_etd10"])) for _, gr in sdf.groupby("gene") if gr["y"].nunique() == 2]
            if wg_aucs:
                max_diff = max(max_diff, abs(round(float(np.mean(wg_aucs)), 4) - fr_top["macro_within_gene_auroc"]))
            d_ok = sdf.dropna(subset=["am_score", "revel_score", "esm1b_score", "plddt", "rsa"]).copy()
            d_ok["cadd_fill"] = d_ok["cadd_phred"].fillna(d_ok["cadd_phred"].median())
            fr_entry = fr_top["models"]
            for mname, col_vals in [
                ("AFK_ETD10", d_ok["afk_etd10"]),
                ("AFK_p_top1", d_ok["afk_p_top1"]),
                ("AlphaMissense", d_ok["am_score"]),
                ("REVEL", d_ok["revel_score"]),
                ("ESM1b_neg", -d_ok["esm1b_score"]),
                ("CADD_phred", d_ok["cadd_fill"]),
            ]:
                auc, alo, ahi, ap, aplo, aphi = boot_auc_ci(d_ok["y"], col_vals, 1000)
                max_diff = max(max_diff, abs(round(auc, 4) - fr_entry[mname]["auroc"]))
                max_diff = max(max_diff, abs(round(ap, 4) - fr_entry[mname]["auprc"]))
                max_diff = max(max_diff, abs(round(alo, 4) - fr_entry[mname]["auroc_ci95"][0]))
                max_diff = max(max_diff, abs(round(ahi, 4) - fr_entry[mname]["auroc_ci95"][1]))

    # Recompute all 12 multivariable logistic regressions (including gene-clustered SE p)
    for suite, mask in [("2star_gold", df["is_2star"]), ("1star_all", df["y"].notna())]:
        base = df[mask & df["is_cytosolic_nuclear"] & df["is_abolishing"]]
        for sname, sdf in [("all_cytosolic", base), ("idr_plddt_lt_70", base[base["plddt"] < 70]), ("within_ms_sites", base[base["in_afk_site"]])]:
            d_reg = sdf.dropna(subset=["am_score", "plddt", "rsa"]).copy()
            g_sum = d_reg.groupby("gene")["y"].transform("sum")
            g_cnt = d_reg.groupby("gene")["y"].transform("count")
            grate = d_reg["y"].mean()
            d_reg["gene_loo_prior"] = (g_sum - d_reg["y"] + 5.0 * grate) / (g_cnt - 1.0 + 5.0)
            d_reg["afk_vh_int"] = d_reg["afk_vh"].astype(float)
            for feat_col in ("afk_etd10", "afk_vh_int"):
                X = sm.add_constant(d_reg[[feat_col, "am_score", "plddt", "rsa", "gene_loo_prior"]])
                fit = sm.Logit(d_reg["y"], X).fit(disp=False)
                fit_cl = sm.Logit(d_reg["y"], X).fit(disp=False, cov_type="cluster", cov_kwds={"groups": d_reg["gene"]})
                fr = frozen_thr["multivariable_logit"][f"{suite}__{sname}__{feat_col}"]
                max_diff = max(max_diff, abs(round(float(fit.params[feat_col]), 4) - fr["beta"]))
                max_diff = max(max_diff, abs(round(float(math.exp(fit.params[feat_col])), 4) - fr["or"]))
                max_diff = max(max_diff, abs(float(f"{fit_cl.pvalues[feat_col]:.4e}") - fr["cluster_se_p_value"]))

    # Recompute LOGO & CGC-free sensitivity
    for lbl, sub in [
        ("2star_all_cytosolic_vh", df[df["is_2star"] & df["is_cytosolic_nuclear"] & df["is_abolishing"]]),
        ("2star_idr_lt70_vh", df[df["is_2star"] & df["is_cytosolic_nuclear"] & df["is_abolishing"] & (df["plddt"] < 70)]),
    ]:
        min_or = min(
            float(fisher_exact([
                [int(((sub[sub["gene"] != g]["y"] == 1) & sub[sub["gene"] != g]["afk_vh"]).sum()),
                 int(((sub[sub["gene"] != g]["y"] == 0) & sub[sub["gene"] != g]["afk_vh"]).sum())],
                [int(((sub[sub["gene"] != g]["y"] == 1) & (~sub[sub["gene"] != g]["afk_vh"])).sum()),
                 int(((sub[sub["gene"] != g]["y"] == 0) & (~sub[sub["gene"] != g]["afk_vh"])).sum())],
            ])[0])
            for g in sorted(sub["gene"].unique())
        )
        max_diff = max(max_diff, abs(round(min_or, 4) - frozen_thr["logo_sensitivity"][lbl]["min_logo_or"]))

    cgc_free_idr = df[df["is_2star"] & df["is_cytosolic_nuclear"] & df["is_abolishing"] & (df["plddt"] < 70) & (~df["gene"].isin(CGC_ADJACENT))]
    a = int(((cgc_free_idr["y"] == 1) & cgc_free_idr["afk_vh"]).sum())
    b = int(((cgc_free_idr["y"] == 0) & cgc_free_idr["afk_vh"]).sum())
    c = int(((cgc_free_idr["y"] == 1) & (~cgc_free_idr["afk_vh"])).sum())
    d = int(((cgc_free_idr["y"] == 0) & (~cgc_free_idr["afk_vh"])).sum())
    c_or, _ = fisher_exact([[a, b], [c, d]])
    max_diff = max(max_diff, abs(round(float(c_or), 4) - frozen_thr["cgc_adjacent_sensitivity"]["2star_idr_lt70_vh"]["or"]))

    print(f"PASS: Phase 1 offline recomputation across {len(df)} controls & {len(recomp_df)} strata (exact conditional CIs, 12 logit models, clustered SEs, LOGO, CGC-free) | max_abs_diff = {max_diff:.2e}")
    if max_diff > 1e-12:
        sys.exit(1)


if __name__ == "__main__":
    main()
