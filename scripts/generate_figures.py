#!/usr/bin/env python3
"""Deterministic publication-grade figure generator for D06 (300 DPI PNG + vector PDF).

Reads strictly from frozen data/ files and uses SOURCE_DATE_EPOCH=1766908800 and
fixed Matplotlib PDF/PNG metadata for bit-identical offline reproducibility.
"""
import json
import os
from decimal import Decimal, ROUND_HALF_UP
os.environ.setdefault("SOURCE_DATE_EPOCH", "1766908800")
os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.4,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.hashsalt": "brightburrow-d05",
})

PAL = {
    "navy": "#1B365D",
    "teal": "#0D9488",
    "crimson": "#BE123C",
    "amber": "#D97706",
    "slate": "#64748B",
    "light": "#E2E8F0",
    "purple": "#7C3AED",
    "green": "#15803D",
}

PDF_META = {
    "Creator": "BrightBurrow Labs D06 Pipeline",
    "Producer": "Matplotlib",
    "CreationDate": None,
}
PNG_META = {"Software": "BrightBurrow Labs D06 Pipeline"}


def fmt_rhu(val, ndigits=1):
    q = Decimal("1") if ndigits == 0 else Decimal("1." + "0" * ndigits)
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def save_fig(fig, stem):
    fig.savefig(f"{stem}.png", dpi=300, bbox_inches="tight", metadata=PNG_META)
    fig.savefig(f"{stem}.pdf", bbox_inches="tight", metadata=PDF_META)
    plt.close(fig)


def make_fig1(root):
    cal = pd.read_parquet(os.path.join(root, "data", "calibration_clinvar_st_controls.parquet"))
    cal_sum = pd.read_csv(os.path.join(root, "data", "calibration_summary.tsv"), sep="\t")
    with open(os.path.join(root, "data", "calibration_thresholds.json")) as f:
        thr = json.load(f)

    fig = plt.figure(figsize=(17.4, 5.2))
    axA = fig.add_axes([0.045, 0.13, 0.215, 0.77])
    axB = fig.add_axes([0.460, 0.13, 0.250, 0.77])
    axC = fig.add_axes([0.760, 0.13, 0.228, 0.77])

    # Panel A: AFK 5-Tier Pathogenicity Ladder (n=207 >=2* MS sites) + Median RSA overlay
    ladder = thr["tier_ladder"]["2star_gold"]
    tiers = [r["tier"].replace(" ", "\n") for r in ladder]
    pfrac = [100.0 * r["n_plp"] / max(1, r["n_total"]) for r in ladder]
    rsas = [100.0 * r["median_rsa"] for r in ladder]
    ns = [f"{r['n_plp']}/{r['n_total']}" for r in ladder]
    colors = [PAL["slate"], PAL["slate"], "#3B82F6", PAL["amber"], PAL["crimson"]]

    x = np.arange(len(tiers))
    bars = axA.bar(x, pfrac, width=0.56, color=colors, edgecolor="#1E293B", linewidth=0.6, zorder=3)
    axA.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
    for bar, pf, nlbl in zip(bars, pfrac, ns):
        axA.text(bar.get_x() + bar.get_width() / 2, pf + 2.0, f"{fmt_rhu(pf, 1)}%\n({nlbl})", ha="center", va="bottom", fontsize=7.1, fontweight="bold")
    axA.set_xticks(x)
    axA.set_xticklabels(tiers)
    axA.set_ylim(0, 108)
    axA.set_ylabel("Pathogenic Fraction (% >=2* P/LP)")
    axA.set_title("A. AFK 5-Tier Pathogenicity Ladder (n=207 MS)")

    axA2 = axA.twinx()
    axA2.spines["top"].set_visible(False)
    axA2.plot(x, rsas, color=PAL["teal"], marker="o", linewidth=1.8, markersize=5.5, label="Median 3D RSA (%)", zorder=5)
    axA2.set_ylim(0, 108)
    axA2.set_ylabel("Median 3D Solvent Exposure RSA (%)", color=PAL["teal"])
    axA2.tick_params(axis="y", colors=PAL["teal"])
    axA2.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel B: Forest Plot using EXACT conditional 95% CIs (Fisher) & Confounder-Adjusted Logit + Twin Null Controls
    specs = [
        ("Raw MS site (All Cyto, >=2*)", "2star_gold", "all_cytosolic_abolishing", "any_ms_afk_site", PAL["slate"]),
        ("UniProt MOD_RES (>=2*)", "2star_gold", "all_cytosolic_abolishing", "uniprot_mod_res", "#3B82F6"),
        ("AFK Very High (All Cyto, >=2*)", "2star_gold", "all_cytosolic_abolishing", "afk_very_high", PAL["navy"]),
        ("AFK Very High (Within MS, >=2*)", "2star_gold", "within_ms_sites", "afk_very_high", PAL["navy"]),
        ("AFK Very High (Surface RSA>=0.20)", "2star_gold", "surface_rsa_ge_0.20", "afk_very_high", PAL["teal"]),
        ("AFK Very High (IDR pLDDT<70)", "2star_gold", "idr_plddt_lt_70", "afk_very_high", PAL["crimson"]),
        ("AFK Very High (MS & IDR <70)", "2star_gold", "ms_and_idr_plddt_lt_70", "afk_very_high", PAL["crimson"]),
        ("Adj. Logit: AFK VH (All Cyto, >=2*)", "LOGIT", "2star_gold__all_cytosolic__afk_vh_int", None, PAL["purple"]),
        ("Adj. Logit: AFK VH (IDR <70, >=2*)", "LOGIT", "2star_gold__idr_plddt_lt_70__afk_vh_int", None, PAL["purple"]),
        ("Neg Ctrl: Non-Cytosolic (>=1*)", "neg_ctrl_non_cytosolic", "1star_all", "afk_high_or_vh", "#94A3B8"),
        ("Neg Ctrl: Non-Abolishing (>=1*)", "neg_ctrl_non_abolishing_ST_DE", "1star_all", "afk_high_or_vh", "#94A3B8"),
    ]
    y_pos = np.arange(len(specs))[::-1]
    axB.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, zorder=1)
    axB.axhspan(-0.5, 1.5, color="#F1F5F9", alpha=0.85, zorder=0)
    axB.grid(axis="x", linestyle=":", alpha=0.35, zorder=0)

    for yp, (lbl, su, st, ft, col) in zip(y_pos, specs):
        if su == "LOGIT":
            lg = thr["multivariable_logit"][st]
            orv, lo, hi, pv = lg["or"], lg["or_ci95"][0], lg["or_ci95"][1], lg["p_value"]
        else:
            row = cal_sum[(cal_sum["suite"] == su) & (cal_sum["stratum"] == st) & (cal_sum["feature"] == ft)].iloc[0]
            orv = float(row["odds_ratio"])
            lo, hi, pv = float(row["or_ci95_lo"]), float(row["or_ci95_hi"]), float(row["fisher_p"])
        axB.errorbar(orv, yp, xerr=[[max(0.0, orv - lo)], [max(0.0, hi - orv)]], fmt="o", color=col, ecolor=col, capsize=3, markersize=5.2, linewidth=1.35, zorder=4)
        p_txt = f"p={pv:.1e}" if pv < 0.01 else f"p={fmt_rhu(pv, 2)}"
        axB.text(min(hi * 1.15, 115), yp, f"OR={fmt_rhu(orv, 2)} ({p_txt})", va="center", ha="left", fontsize=6.9, color="#1E293B")

    axB.set_xscale("log")
    axB.set_xlim(0.015, 1600)
    axB.set_yticks(y_pos)
    axB.set_yticklabels([s[0] for s in specs], fontsize=7.5)
    axB.set_xlabel("Odds Ratio (log scale, Exact 95% CI)")
    axB.set_title("B. Enrichment, Adjusted Logit & Null Controls")

    # Panel C: 3D pLDDT vs RSA Landscape for >=2* Cytosolic Abolishing Controls
    g2 = cal[cal["is_2star"] & cal["is_cytosolic_nuclear"] & cal["is_abolishing"]].dropna(subset=["plddt", "rsa"])
    axC.axvspan(0, 70, color="#FEF2F2", alpha=0.55, zorder=0, label="IDR / Flexible Loop (pLDDT < 70)")
    axC.axvline(70, color=PAL["crimson"], linestyle="--", linewidth=1.0, alpha=0.75, zorder=1)
    axC.axhline(0.20, color=PAL["teal"], linestyle=":", linewidth=1.0, alpha=0.75, zorder=1)

    bg_b = g2[(g2["y"] == 0) & (~g2["afk_vh"])]
    bg_p = g2[(g2["y"] == 1) & (~g2["afk_vh"])]
    vh_b = g2[(g2["y"] == 0) & (g2["afk_vh"])]
    vh_p = g2[(g2["y"] == 1) & (g2["afk_vh"])]

    axC.scatter(bg_b["plddt"], bg_b["rsa"], s=10, color="#CBD5E1", alpha=0.45, label="Other B/LB", zorder=2)
    axC.scatter(bg_p["plddt"], bg_p["rsa"], s=10, color="#93C5FD", alpha=0.35, label="Other P/LP", zorder=2)
    axC.scatter(vh_b["plddt"], vh_b["rsa"], s=42, color=PAL["amber"], marker="s", edgecolor="#1E293B", linewidth=0.6, label=f"AFK Very High B/LB (n={len(vh_b)})", zorder=4)
    axC.scatter(vh_p["plddt"], vh_p["rsa"], s=52, color=PAL["crimson"], marker="D", edgecolor="white", linewidth=0.5, label=f"AFK Very High P/LP (n={len(vh_p)})", zorder=5)

    axC.text(44, 0.96, "IDR Frontier\n15 P/LP vs 5 B/LB\nOR=16.81 (p=1.7e-8)", ha="center", va="top", fontsize=7.2, fontweight="bold", color=PAL["crimson"], bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=PAL["crimson"], alpha=0.92))
    axC.set_xlim(18, 102)
    axC.set_ylim(-0.02, 1.03)
    axC.set_xlabel("AlphaFold DB Residue Confidence (pLDDT)")
    axC.set_ylabel("3D Relative Solvent Accessibility (RSA)")
    axC.set_title("C. 3D Structural Landscape (>=2* Controls, n=913)")
    axC.legend(loc="lower left", fontsize=6.6, frameon=True, framealpha=0.92)

    save_fig(fig, os.path.join(root, "figures", "fig1_calibration_idr_paradox"))


def make_fig2(root):
    df = pd.read_csv(os.path.join(root, "data", "vetted_shortlist_20.tsv"), sep="\t")
    n = len(df)
    y = np.arange(n)[::-1]

    fig, axes = plt.subplots(1, 4, figsize=(15.6, 8.0), sharey=True, gridspec_kw={"width_ratios": [1.65, 1.05, 1.05, 1.95]})
    plt.subplots_adjust(wspace=0.14, top=0.89)

    ylabels = [
        f"{r['gene']} {r['protein_change']}  ({'ACMG' if r['is_acmg_sf32'] else r['clinical_domain'].split('_')[0]}{', T2' if r['invivo_evidence_tier']=='Tier2_Exploratory' else ''})"
        for _, r in df.iterrows()
    ]

    ax = axes[0]
    cols_a = [PAL["crimson"] if r["prioritization_stratum"] != "Dual_Concordant_Kinase_Resolved" else PAL["navy"] for _, r in df.iterrows()]
    ax.barh(y, df["afk_etd10"], height=0.68, color=cols_a, alpha=0.88, edgecolor="#1E293B", linewidth=0.5, zorder=3)
    ax.axvline(2.75, color="#334155", linestyle="--", linewidth=1.0)
    ax.grid(axis="x", linestyle=":", alpha=0.35, zorder=0)
    for yp, (_, r) in zip(y, df.iterrows()):
        cis_tag = "*cis+" if r["afk_top1_is_cis"] else ""
        ax.text(r["afk_etd10"] + 0.08, yp, f"{fmt_rhu(r['afk_etd10'], 2)} | {cis_tag}{r['afk_ext1_gene']} ({fmt_rhu(r['afk_ext1_prob'], 2)})", va="center", fontsize=6.9, color="#0F172A")
    ax.set_xlim(0, 6.7)
    ax.set_yticks(y)
    ax.set_yticklabels(ylabels, fontsize=7.5, fontweight="bold")
    ax.set_xlabel("AFK Site Trust ETD@10 & External Kinase P(k,s)")
    ax.set_title("A. AlphaFold Kinome Signal")

    ax = axes[1]
    ax.axvspan(0, 70, color="#FEF2F2", alpha=0.6, zorder=0)
    ax.axvline(70, color=PAL["crimson"], linestyle="--", linewidth=1.0, zorder=2)
    c_pl = [PAL["crimson"] if v < 70 else PAL["teal"] for v in df["plddt"]]
    ax.scatter(df["plddt"], y, s=55, c=c_pl, edgecolor="#0F172A", linewidth=0.5, zorder=4)
    ax.hlines(y, 0, df["plddt"], color=c_pl, alpha=0.35, linewidth=1.2, zorder=3)
    for yp, v in zip(y, df["plddt"]):
        ax.text(v + 2.5, yp, f"{fmt_rhu(v, 1)}", va="center", fontsize=6.8)
    ax.set_xlim(0, 118)
    ax.set_xlabel("AFDB pLDDT (16/20 < 70 IDR)")
    ax.set_title("B. Disorder Context")

    ax = axes[2]
    ax.axvline(0.20, color=PAL["teal"], linestyle="--", linewidth=1.0, zorder=2)
    ax.barh(y, df["rsa"], height=0.55, color=PAL["teal"], alpha=0.82, edgecolor="#0F172A", linewidth=0.4, zorder=3)
    for yp, v in zip(y, df["rsa"]):
        ax.text(v + 0.02, yp, f"{fmt_rhu(v, 2)}", va="center", fontsize=6.8)
    ax.set_xlim(0, 1.08)
    ax.set_xlabel("3D Shrake-Rupley RSA (>=0.20)")
    ax.set_title("C. Surface Exposure")

    ax = axes[3]
    ax.axvline(0.564, color=PAL["amber"], linestyle="--", linewidth=1.0, zorder=2)
    ax.axvspan(0, 0.564, color="#FFFBEB", alpha=0.65, zorder=0)
    for yp, (_, r) in zip(y, df.iterrows()):
        am = r["am_score"]
        if pd.notna(am):
            col = PAL["navy"] if am >= 0.564 else PAL["amber"]
            ax.scatter(am, yp, s=52, color=col, edgecolor="#0F172A", linewidth=0.5, zorder=4)
            ax.hlines(yp, 0, am, color=col, alpha=0.35, linewidth=1.2, zorder=3)
            am_txt = f"AM={fmt_rhu(am, 2)}"
        else:
            ax.scatter(0.03, yp, s=46, color=PAL["slate"], marker="x", linewidth=1.5, zorder=4)
            am_txt = "AM=NA"
        ac_txt = "AC=0" if r["gnomad_v4_ac"] == 0 else f"AC={r['gnomad_v4_ac']}"
        tags = []
        if r["string_9606_ext1"] > 0:
            tags.append(f"STR {fmt_rhu(r['string_9606_ext1'], 2)}")
        elif r["string_9606_best_top5"] != "none":
            sval = float(r["string_9606_best_top5"].split(":")[1])
            tags.append(f"STR {fmt_rhu(sval, 2)}")
        if r["reactome_shared_count"] > 0:
            tags.append(f"R-HSA({r['reactome_shared_count']})")
        if r["uniprot_mod_res"]:
            tags.append("UP-PTM")
        ax.text(1.06, yp, f"{am_txt} | {ac_txt} | {', '.join(tags)}", va="center", fontsize=6.4, color="#1E293B")
    ax.set_xlim(0, 2.95)
    ax.set_xticks([0.0, 0.25, 0.564, 0.8, 1.0])
    ax.set_xticklabels(["0.0", "0.25", "0.56", "0.8", "1.0"])
    ax.set_xlabel("AlphaMissense Score & Human In-Vivo Badges")
    ax.set_title("D. Blind-Spot Contrast & In-Vivo Support")

    p_bs = mpatches.Patch(color=PAL["crimson"], alpha=0.88, label="AlphaMissense Blind-Spot / Unscored Rescue (n=14)")
    p_dc = mpatches.Patch(color=PAL["navy"], alpha=0.88, label="Dual-Concordant Kinase-Nominated Switch (n=6)")
    p_thr = plt.Line2D([0], [0], color="#334155", linestyle="--", label="AFK Very High Cutoff (ETD@10 >= 2.75)")
    fig.legend(handles=[p_bs, p_dc, p_thr], loc="upper center", bbox_to_anchor=(0.5, 0.955), ncol=3, frameon=True, fontsize=7.8)
    fig.suptitle("20 Never-Assayed Germline Mendelian Phosphosite-Abolishing ClinVar VUS (19 Non-Oncology Genes, 0 Prior Art, gnomAD v4 < 1e-4)", fontsize=10.4, fontweight="bold", y=0.985)
    save_fig(fig, os.path.join(root, "figures", "fig2_shortlist_20_landscape"))


def make_fig3(root):
    with open(os.path.join(root, "data", "flagship_plddt_profiles.json")) as f:
        profs = json.load(f)
    sl = pd.read_csv(os.path.join(root, "data", "vetted_shortlist_20.tsv"), sep="\t")

    fig, axes = plt.subplots(2, 2, figsize=(14.0, 7.9))
    plt.subplots_adjust(hspace=0.40, wspace=0.22, top=0.91)

    panels = [
        ("TNNI3", "A. Cardiac Troponin I (TNNI3, HCM7 — ACMG SF v3.2)", [
            (23, (5, 7)),
            (42, (103, 18)),
        ]),
        ("TSC2", "B. Tuberin (TSC2, Tuberous Sclerosis 2 — ACMG SF v3.2)", [
            (939, (1120, 48)),
        ]),
        ("CFTR", "C. CFTR Channel (Cystic Fibrosis — R-Domain AM Blind Spot)", [
            (790, (860, 44)),
        ]),
        ("DEPDC5", "D. GATOR1 Subunit DEPDC5 (Familial Focal Epilepsy — UPm=0 AM Blind Spot)", [
            (1531, (680, 48)),
        ]),
    ]

    for ax, (gene, title, site_specs) in zip(axes.flat, panels):
        pr = profs[gene]
        L = pr["length"]
        xs = np.arange(1, L + 1)
        ys = np.array(pr["plddt"], dtype=float)

        for dom in pr["domains"]:
            ax.axvspan(dom["start"], dom["end"], color="#EFF6FF", alpha=0.85, zorder=0)
            mid = (dom["start"] + dom["end"]) / 2
            ax.text(mid, 106.5, dom["name"], ha="center", va="top", fontsize=7.0, color="#1D4ED8", fontweight="bold")

        ax.axhline(70, color=PAL["crimson"], linestyle="--", linewidth=0.9, alpha=0.65, zorder=1)
        ax.axhline(50, color=PAL["amber"], linestyle=":", linewidth=0.8, alpha=0.6, zorder=1)
        ax.plot(xs, ys, color=PAL["navy"], linewidth=1.15, zorder=3)
        ax.fill_between(xs, 0, ys, where=(ys < 70), color="#FECDD3", alpha=0.45, zorder=2)

        for pos, (tx, ty) in site_specs:
            row = sl[(sl["gene"] == gene) & (sl["aa_pos"] == pos)].iloc[0]
            pv = ys[pos - 1]
            ax.scatter([pos], [pv], s=85, color=PAL["crimson"], edgecolor="white", linewidth=0.9, zorder=6)
            am_s = f"AM={fmt_rhu(row['am_score'], 3)}" if pd.notna(row["am_score"]) else "AM=NA"
            ann = (
                f"{row['protein_change']} (ETD={fmt_rhu(row['afk_etd10'], 2)})\n"
                f"{row['afk_ext1_gene']} P={fmt_rhu(row['afk_ext1_prob'], 2)} | RSA={fmt_rhu(row['rsa'], 2)}\n"
                f"pLDDT={fmt_rhu(pv, 1)} | {am_s}\n"
                f"Peptide: {row['motif15_wt']}"
            )
            ax.annotate(
                ann,
                xy=(pos, pv),
                xytext=(tx, ty),
                fontsize=6.6,
                fontfamily="monospace",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=PAL["crimson"], alpha=0.96),
                arrowprops=dict(arrowstyle="->", color=PAL["crimson"], lw=1.25),
                zorder=7,
            )

        ax.set_xlim(1, L)
        ax.set_ylim(0, 111)
        ax.set_xlabel("Canonical Residue Position (UniProt)")
        ax.set_ylabel("AlphaFold DB pLDDT")
        ax.set_title(title)

    fig.suptitle("Structural Disorder Profiles, PAE Rigid Domains, and Bench-Ready 15-mer Peptide Targets for Flagship Shortlist Switches", fontsize=10.3, fontweight="bold", y=0.975)
    save_fig(fig, os.path.join(root, "figures", "fig3_flagship_assays_architecture"))


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    os.makedirs(os.path.join(root, "figures"), exist_ok=True)
    make_fig1(root)
    make_fig2(root)
    make_fig3(root)
    print("Generated fig1, fig2, fig3 (300 DPI PNG + vector PDF) cleanly from frozen data/.")


if __name__ == "__main__":
    main()
