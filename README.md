# Calibrated AlphaFold Kinome Prioritization of 20 Never-Assayed Germline Mendelian Phosphosite-Abolishing VUS Across 19 Non-Oncology Disease Genes

**BrightBurrow Labs** (`https://brightburrowlabs.com` | `research@brightburrowlabs.com`)  
**Zenodo Concept DOI:** [`10.5281/zenodo.25720114`](https://doi.org/10.5281/zenodo.25720114) (always resolves to latest release; `v1.0.0` pinned archive `10.5281/zenodo.25720115`)  
**GitHub Release:** [`brightburrow/alphafold-kinome-phosphosite-vus` (`v1.0.0`)](https://github.com/brightburrow/alphafold-kinome-phosphosite-vus/releases/tag/v1.0.0)

> [!IMPORTANT]
> **Non-Commercial Research License & Clinical Scope:** Code in `scripts/` is MIT-licensed (`LICENSE`). Derived tables in `data/` incorporate predictions from **AlphaFold Kinome (`CC BY-NC 4.0`, non-commercial research use only — https://alphafold.ebi.ac.uk/terms)** alongside UniProt (https://www.uniprot.org/help/license) and EPSD (https://epsd.biocuckoo.cn/). See `THIRD_PARTY_NOTICES.md`. All prioritized variants are **computational molecular hypotheses intended strictly for preclinical wet-lab validation** (e.g., recombinant kinase + synthetic peptide assays and cellular Phos-tag SDS-PAGE), not clinical diagnoses or ACMG/AMP variant reclassifications.

---

## Key Empirical Findings

1. **The Mass-Spectrometry Phosphosite Paradox in Germline Mendelian Disease:** Across **323 AFK-covered non-oncology germline Mendelian disease proteins** (`3,303` canonical-verified GRCh38 ClinVar Ser/Thr missense controls, strictly applying a `111`-gene oncology/CGC blocklist that removed `2` seed-panel overlaps `CTNNB1`/`SMAD4`; `913` gold-standard `>=2*` and `2,079` `>=1*` cytosolic/nuclear direct phosphosite-abolishing `S/T -> non-S/T/D/E` controls with `100%` AlphaFold DB `pLDDT` and Shrake–Rupley 3D `RSA` coverage, `3,020/3,303 = 91.4%` across all controls including non-cytosolic), raw mass-spectrometry phosphosite membership (`Any MS-indexed site`) is actually **depleted** for pathogenicity (`>=2*` `OR = 0.77`, exact conditional 95% CI `[0.56, 1.07]`, `p = 0.114`, within-gene Cochran–Mantel–Haenszel `CMH OR = 0.52`, `p = 0.0133`; `>=1*` `OR = 0.63`, `[0.50, 0.78]`, `p = 2.21e-5`, `CMH OR = 0.46`, `p = 6.81e-6`), because bulk phosphoproteomics disproportionately samples benign-tolerant surface loops.
2. **AlphaFold Kinome `Very High` (`ETD@10 >= 2.75`) Inverts Depletion into Strong Enrichment—Especially Inside Intrinsically Disordered Regions (`pLDDT < 70`):**
   - **All cytosolic/nuclear abolishing (`>=2*`, `n = 913`):** `AFK Very High` achieves **`OR = 4.83`** (exact conditional 95% CI `[1.93, 14.38]`, Fisher `p = 1.51e-4`, `PPV = 82.4%`, `28/34` P/LP; Leave-One-Gene-Out minimum `OR = 4.02`, max `p = 1.20e-3`).
   - **Within MS-indexed sites (`>=2*`, `n = 207`):** Pathogenicity across all 5 AFK tiers dips slightly from `very low` (`37.0%`, `17/46`) to `low` (`31.3%`, `15/48`) before rising monotonically through `medium` (`38.6%`, `22/57`) and `high` (`54.5%`, `12/22`) to **`82.4%` (`very high`, `28/34`; `OR = 7.57`, `[2.85, 23.33]`, `p = 2.56e-6`; macro within-gene `AUROC = 0.6974` across 13 paired genes)** while median 3D solvent exposure remains high (`RSA = 0.621`), ruling out buried-core folding artifacts.
   - **Inside Intrinsically Disordered Regions (`pLDDT < 70`, `>=2*`, `n = 370`)**—the disordered regime excluded by structured-only (`pLDDT >= 70`) oncology screens—`AFK Very High` achieves **`OR = 16.81`** (exact 95% CI `[5.45, 60.93]`, `p = 1.69e-8`; `15/68` P/LP vs. `5/302` B/LB; LOGO min `OR = 12.33`, max `p = 4.57e-6`), and **`OR = 18.43`** (`[5.16, 72.79]`, `p = 1.29e-7`) among disordered MS-indexed sites (full `n = 120` `ETD@10 AUROC = 0.7372`; complete-case baseline comparison `n = 116` `AFK ETD@10 AUROC = 0.7267` vs. `AlphaMissense 0.9261`, `REVEL 0.9476`). Excluding 30 dual germline-Mendelian / CGC-adjacent signaling genes (e.g., `TSC2`, `MTOR`, `RAF1`, `PTPN11`, `TGFBR1/2`) still preserves `>=2* IDR <70` **`OR = 16.29`** (`[3.92, 94.34]`, `p = 8.05e-6`).
   - **Independent Signal After Confounder Adjustment (`genenull`-Aware):** In multivariable logistic regression adjusting simultaneously for **`AlphaMissense`**, **continuous `pLDDT`**, **3D `RSA`**, and an **empirical-Bayes leave-one-out gene pathogenic prior**, binary `AFK Very High` retains statistically significant independent signal across all 6/6 strata—`>=2*` all cytosolic **`Adj. OR = 9.41`** (`[1.99, 44.60]`, `p = 4.74e-3`, gene-clustered SE `p = 2.40e-3`), `>=2*` within MS **`Adj. OR = 7.91`** (`p = 1.36e-2`, clustered `p = 8.47e-3`), `>=2*` IDR `< 70` **`Adj. OR = 8.11`** (`p = 4.07e-2`, clustered `p = 4.35e-2`), and `>=1*` IDR `< 70` **`Adj. OR = 4.21`** (`p = 1.98e-2`, clustered `p = 4.97e-2`)—whereas continuous linear `ETD@10` reaches `p < 0.05` in only 1/6 strata (`>=1* IDR`, `p = 4.64e-2`) because enrichment is sharply thresholded at `ETD@10 >= 2.75`. Within-gene CMH tests are underpowered due to sparse doubly-informative genes (`1–12` genes in `>=2*` strata; `0/38` AFK CMH tests reach `p < 0.05`), though directionally concordant (`CMH OR = 2.00–inf` across `AFK Very High` strata in `calibration_summary.tsv`).
   - **Twin Mechanistic Negative Controls (`>=1*`) Confirm Specificity:** Zero pathogenic enrichment occurs for **non-cytosolic (extracellular / lumenal / transmembrane)** abolishing variants (`>=1*`, `n = 956`, `AFK High+VH` `OR = 0.29`, `[0.02, 4.03]`, `p = 0.222`) or **non-abolishing (`S<->T` conservative and `S/T -> D/E` phosphomimetic)** cytosolic substitutions (`>=1*`, `n = 203`, `OR = 0.70`, `[0.12, 2.80]`, `p = 0.762`).
3. **20 Never-Assayed Germline Mendelian Phosphosite-Abolishing VUS Across 19 Non-Oncology Genes:** Screening `17,310` canonical-verified pure ClinVar VUS through our calibrated gates (`AFK Very High`, `ext1_prob >= 0.42`, `RSA >= 0.20`, cytosolic/nuclear topology, zero same-codon ClinVar B/LB collisions, live gnomAD v4 all-ancestry `max AF < 1e-4`, strict `0` prior allele publications across ClinVar PMIDs, PubMed, Europe PMC Open Access full text, OpenAlex, and initiator-Met-1 offsets, plus ghost-kinase exclusion and human `R-HSA-*` Reactome / STRING `9606` / UniProt PTM *in vivo* concordance) yields **20 bench-ready VUS (`17` Tier-1 High-Concordance + `3` Tier-2 Exploratory)**:
   - **16/20 (`80.0%`)** reside inside **intrinsically disordered or flexible regulatory loops (`pLDDT < 70`)**; **4/20** sit on solvent-exposed ordered surfaces (`RSA = 0.242–0.448`).
   - **14/20 (`70.0%`)** are **missed (`AlphaMissense < 0.564`, `n = 12`) or unscored (`n = 2`) by AlphaMissense**; **6/20** are dual-concordant switches (`AM >= 0.564`) where AFK nominates the candidate upstream kinase for a 1-week ~$500–$800 synthetic peptide (`19x` 15-mer plus `TPM1` C-terminal 9-mer / N-extended 15-mer) assay.
   - **13/20 (`65.0%`)** are **completely absent (`AC = 0`) from gnomAD v4**; **13/20 (`65.0%`)** are **unannotated in UniProt `MOD_RES`**, while **7/20** represent never-assayed human germline alleles directly abolishing curated physiological phosphosites (`TNNI3 S23F`, `TNNI3 S42F`, `TSC2 S939R`, `CFTR S790C`, `TGFBR1 S165L`, `TPM1 S283Y`, `KRT5 S75Y`). **6/20** occur in **ACMG SF v3.2** actionable genes (`TNNI3`, `TPM1`, `TSC2`, `TGFBR1`, `TGFBR2`; note `TSC2` is grouped under Cancer in ACMG SF v3.2 / CGC Tier 1 alongside its primary Mendelian neurodevelopmental syndrome, Tuberous Sclerosis Complex 2).

---

## Vetted 20-Variant Shortlist (`data/vetted_shortlist_20.tsv`)

All displayed decimals use uniform `ROUND_HALF_UP` from exact unrounded data. `R-HSA` = exact deduplicated *Homo sapiens* shared Reactome pathways.

| # | Gene (Tier) | Variant (ClinVar ID) | GRCh38 Coordinate | ETD@10 | Top Ext Kinase (`P`) | pLDDT / RSA | AM / CADD | gnomAD v4 AC (`max AF`) | *In Vivo* Support (Human) |
|---:|---|---|---|---:|---|---|---|---|---|
| 1 | `HSPB1` (T1) | `p.Ser158Cys` (`1401746`) | `chr7:76304028:C>G` | `4.19` | `MAPK14` (`0.60`) | `93.6` / `0.242` | `NA` / `28.4` | `2` (`5.17e-5`) | STRING `0.910`, R-HSA(8) |
| 2 | `TCF4` (T1) | `p.Ser528Tyr` (`2833743`) | `chr18:55232575:G>T` | `4.04` | `CSNK2A1` (`0.67`) | `40.0` / `0.699` | `0.209` / `28.4` | `0` (`0`) | R-HSA(14), `CSNK1A1` STR `0.257` |
| 3 | `TGFBR2` (T1) | `p.Ser198Arg` (`3069845`) | `chr3:30671777:T>A` | `3.89` | `*cis*`+`AKT1` (`0.46`) | `53.5` / `0.333` | `0.137` / `7.2` | `0` (`0`) | STRING `0.570`, R-HSA(3) |
| 4 | `TNNI3` (T1) | `p.Ser42Phe` (`935022`) | `chr19:55156628:G>A` | `3.76` | `PRKCB` (`0.49`) | `91.2` / `0.448` | `0.952` / `32.0` | `0` (`0`) | UP-PTM, `PRKCA` STR `0.198` |
| 5 | `TGFBR1` (T1) | `p.Ser165Leu` (`4802228`) | `chr9:99132659:C>T` | `3.60` | `*cis*`+`PRKCA` (`0.43`) | `31.2` / `0.518` | `0.326` / `23.1` | `0` (`0`) | UP-PTM, STRING `0.506`, R-HSA(1) |
| 6 | `KRT5` (T1) | `p.Ser75Tyr` (`982659`) | `chr12:52520073:G>T` | `3.59` | `PRKACB` (`0.49`) | `31.8` / `0.672` | `0.721` / `24.2` | `11` (`3.50e-5`) | UP-PTM, R-HSA(1), `AKT1` STR `0.483` |
| 7 | `BICD2` (T2) | `p.Ser30Cys` (`949791`) | `chr9:92764656:G>C` | `3.56` | `PRKACB` (`0.44`) | `79.4` / `0.411` | `0.113` / `29.7` | `0` (`0`) | `PAK2` STR `0.190` (exploratory) |
| 8 | `SQSTM1` (T1) | `p.Ser28Arg` (`4788832`) | `chr5:179821020:C>G` | `3.52` | `MAPK8` (`0.47`) | `65.4` / `0.474` | `0.436` / `17.1` | `10` (`3.23e-5`) | STRING `0.425`, R-HSA(18) |
| 9 | `FLNA` (T1) | `p.Ser966Tyr` (`1305055`) | `chrX:154361717:G>T` | `3.48` | `MAPK8` (`0.51`) | `31.8` / `0.291` | `0.303` / `24.6` | `0` (`0`) | STRING `0.399`, R-HSA(3) |
| 10 | `SMC3` (T1) | `p.Ser1077Arg` (`2886320`) | `chr10:110602599:T>A` | `3.42` | `CSNK2A1` (`0.57`) | `34.8` / `0.665` | `0.241` / `17.9` | `9` (`9.26e-6`) | STRING `0.205`, R-HSA(6) |
| 11 | `DEPDC5` (T1) | `p.Thr1531Asn` (`1063350`) | `chr22:31906277:C>A` | `3.41` | `AKT1` (`0.50`) | `38.0` / `0.854` | `0.092` / `24.7` | `2` (`5.17e-5`) | STRING `0.340` (`AKT3 0.517`), R-HSA(2) |
| 12 | `TNNI3` (T1) | `p.Ser23Phe` (`4756663`) | `chr19:55157090:G>A` | `3.36` | `PRKACB` (`0.46`) | `49.6` / `0.628` | `0.873` / `25.7` | `0` (`0`) | UP-PTM, **STRING `0.952`** |
| 13 | `MTOR` (T1) | `p.Ser1821Asn` (`4873640`) | `chr1:11130680:C>T` | `3.32` | `PIM2` (`0.53`)† | `43.2` / `0.590` | `0.120` / `21.9` | `1` (`4.56e-5`) | STRING `0.394` (`CHEK1 0.763`) |
| 14 | `RUNX2` (T1) | `p.Ser196Gly` (`1462248`) | `chr6:45437952:A>G` | `3.24` | `AKT2` (`0.43`) | `98.4` / `0.272` | `0.989` / `26.4` | `0` (`0`) | STRING `0.557` (`AKT1 0.785`), R-HSA(5) |
| 15 | `SLC29A3` (T2) | `p.Ser280Cys` (`2123432`) | `chr10:71362019:C>G` | `3.24` | `PRKACB` (`0.52`) | `34.2` / `0.724` | `0.079` / `5.2` | `0` (`0`) | R-HSA(2) umbrella (exploratory) |
| 16 | `TPM1` (T1) | `p.Ser283Tyr` (`4865887`) | `chr15:63064139:C>A` | `3.24` | `IKBKB` (`0.52`)* | `49.0` / `0.510` | `NA` / `27.0` | `0` (`0`) | UP-PTM (`DAPK1` CaM-dep.) |
| 17 | `TSC2` (T1) | `p.Ser939Arg` (`1510709`) | `chr16:2076565:T>A` | `3.24` | `AKT1` (`0.59`) | `31.2` / `0.577` | `0.998` / `21.2` | `0` (`0`) | UP-PTM, **STRING `0.990`**, R-HSA(18) |
| 18 | `PCDH19` (T2) | `p.Ser758Arg` (`1012004`) | `chrX:100403538:G>T` | `3.22` | `PRKCA` (`0.55`) | `32.2` / `0.556` | `0.303` / `19.1` | `0` (`0`) | R-HSA(1) umbrella (exploratory) |
| 19 | `CFTR` (T1) | `p.Ser790Cys` (`3832566`) | `chr7:117592536:C>G` | `3.19` | `PRKCA` (`0.48`) | `28.9` / `0.694` | `0.101` / `22.7` | `0` (`0`) | UP-PTM, STRING `0.320`, R-HSA(5) |
| 20 | `FOXG1` (T1) | `p.Thr279Asn` (`2444695`) | `chr14:28768115:C>A` | `3.18` | `AKT1` (`0.54`) | `62.7` / `0.542` | `0.773` / `33.0` | `1` (`1.86e-6`) | STRING `0.520`, R-HSA(4) |

*\*`TPM1 S283Y`: Monomeric AFK ranks heart-expressed `IKBKB` (`0.52`) / `CHUK` (`0.47`) top-2, whereas UniProt annotates Ca2+/calmodulin-dependent `DAPK1` (obligate cofactor unmodeled by monomeric AFK; rank #179, `P = 0.01`). Bench protocol tests both arms using either C-terminal 9-mer `HALNDMTSI` or N-extended 15-mer `ISEELDHALNDMTSI`.*  
*†`MTOR S1821N`: Because `PIM2` is hematopoietic-enriched, `Dossier 02` and `data/bench_validation_specs_20.json` pair broadly expressed `PIM1` (`P = 0.52`) alongside `PIM2` (`0.53`).*

---

## Offline Deterministic Reproduction

Requires `uv` (https://docs.astral.sh/uv/). All verification runs **100% offline** from frozen `data/` artifacts with `max_abs_diff = 0.00e+00`:

```bash
./verify.sh
```

## Repository Layout
- `PRIOR_ART.md` — Timestamped multi-venue pre-work prior-art gate (`prior_art_scan.py --verify` PASS) with verbatim quotes from Basu et al. (2026), Duarte (2026, *Kinome-VUS Lab*), Hsieh (2026, *CDL-006 v2.2*), Atanoff (2026), and Harrizi et al. (2026, *genenull*).
- `data/` — Frozen calibration controls (`calibration_clinvar_st_controls.parquet`), stratified calibration summary with exact conditional 95% CIs (`calibration_summary.tsv`), all 12 multivariable logit models, clustered SEs, macro within-gene AUROC & CGC-free sensitivity (`calibration_thresholds.json`), 20-variant shortlist with exact `R-HSA-*` human Reactome counts & Tier-1/Tier-2 labels (`vetted_shortlist_20.tsv`/`.json`), bench-ready peptide/kinase protocols with adjacent-S/T LC-MS/MS caveats (`bench_validation_specs_20.json`), attrition funnel (`attrition_funnel.json`), offline flagship pLDDT curves (`flagship_plddt_profiles.json`), and master `fact_sheet.json`.
- `scripts/` — Deterministic offline verification (`recompute_calibration.py`, `verify_shortlist_integrity.py`) and figure generation (`generate_figures.py`).
- `figures/` — Publication-grade 300 DPI PNG + vector PDF figures (`fig1_calibration_idr_paradox`, `fig2_shortlist_20_landscape`, `fig3_flagship_assays_architecture`).
- `dossiers/` — Index (`dossiers/README.md`) plus four standalone 1-page translational validation dossiers tailored to cardiac sarcomere, mTOR/epilepsy, channel/TGF-beta, and neurodevelopmental/neuromuscular wet labs.
- `paper/` — Compiled manuscript (`paper/main.pdf`), LaTeX source (`paper/main.tex`), and live-verified bibliography (`paper/refs.bib`).
- `SHA256SUMS.txt` — Cryptographic manifest verified by `./verify.sh`.
