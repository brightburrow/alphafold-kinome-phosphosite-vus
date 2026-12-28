# Translational Validation Dossier 03 — Epithelial Channel & TGF-beta Receptor Regulatory Switches (`CFTR`, `TGFBR1`, `TGFBR2`)

**BrightBurrow Labs** (`https://brightburrowlabs.com` | `research@brightburrowlabs.com`)  
**Study:** Calibrated AlphaFold Kinome Prioritization of Germline Mendelian Phosphosite-Abolishing VUS (`D05`)  
**Scope:** Preclinical wet-lab molecular hypotheses prioritized for *in vitro* recombinant kinase + peptide / Phos-tag SDS-PAGE assays (non-commercial research use under AlphaFold Kinome `CC BY-NC 4.0`; not clinical diagnoses).

---

## Clinical Rationale
All three germline ClinVar VUS in this dossier are **completely absent from gnomAD v4 (`AC = 0`)**, sit inside **cytoplasmic intrinsically disordered regulatory regions (`pLDDT = 28.9–53.5`, `RSA = 0.333–0.694`)**, are **classified as benign by AlphaMissense (`AM = 0.101–0.326`)**, and have **zero prior allele publications** across ClinVar PMIDs, PubMed, Europe PMC, OpenAlex, and Met-1 offset checks:
- **`CFTR p.Ser790Cys`** abolishes a curated UniProt `MOD_RES` PKC phosphosite (`Ser790`) directly inside the **disordered regulatory (R) domain (`aa 654–831`)**, confirmed by AFDB PAE analysis as the flexible joint separating `TMD1+NBD1 (1–640)` from `TMD2+NBD2 (843–1434)`.
- **`TGFBR1 p.Ser165Leu`** (Loeys-Dietz 1 / Familial TAAD, **ACMG SF v3.2**) and **`TGFBR2 p.Ser198Arg`** (Loeys-Dietz 2, **ACMG SF v3.2**) sit in the cytoplasmic juxtamembrane regulatory loops flanking the kinase domains, illustrating **Dual-Track AFK reporting** (separating *cis*-autophosphorylation from external *trans* kinases `PRKCA` / `AKT1` per `CDL-006 v2.2`).

## Candidate Specifications

| Gene (UniProt) | ClinVar VUS (Variation ID) | GRCh38 Coord | AFK ETD@10 (Tier) | Dual-Track Kinases (`*cis*` vs. External `P`) | 3D pLDDT / RSA | AlphaMissense / REVEL | gnomAD v4 | *In Vivo* Context |
|---|---|---|---|---|---|---|---|---|
| **`CFTR`** (`P13569`) | `NM_000492.4:c.2369C>G` `p.Ser790Cys` (`VCV3832566`, 1 sub) | `chr7:117592536:C>G` | `3.19` (`very high`) | External #1 `PRKCA` (`0.48`), `PRKCB` (`0.42`) | `28.9` (IDR) / `0.694` | **`0.101` (BS)** / `0.526` | `AC=0` (absent) | UniProt `MOD_RES` (PKC); Disordered R-region (`654–831`); STRING `PRKCA 0.320`; `5` Reactome |
| **`TGFBR2`** (`P37173`) | `NM_003242.6:c.594T>A` `p.Ser198Arg` (`VCV3069845`, 1 sub) | `chr3:30671777:T>A` | `3.89` (`very high`) | *cis* `TGFBR2` (`0.60`); Ext #1 `AKT1` (`0.46`), `PRKCA` (`0.45`) | `53.5` (IDR) / `0.333` | **`0.137` (BS)** / `0.127` | `AC=0` (absent) | Cytoplasmic (`188–567`); **STRING `AKT1 0.570`**; `3` Reactome; **UniProt `MOD_RES = 0`** |
| **`TGFBR1`** (`P36897`) | `NM_004612.4:c.494C>T` `p.Ser165Leu` (`VCV4802228`, 1 sub) | `chr9:99132659:C>T` | `3.60` (`very high`) | *cis* `TGFBR1` (`0.56`); Ext #1 `PRKCA` (`0.43`) | `31.2` (IDR) / `0.518` | **`0.326` (BS)** / `0.184` | `AC=0` (absent) | Cytoplasmic (`148–503`), PAE joint (`114–199`); UniProt `MOD_RES`; **STRING `PRKCA 0.506`** |

## Bench-Ready 1-Week Validation Protocol (~$500–$800 / Variant)
1. **Synthetic 15-mer Paired Peptides (WT vs. Mutant):**
   - `CFTR p.Ser790Cys` (`aa 783–797`): WT `IHRKTTASTRKVSLA` vs. Mut `IHRKTTACTRKVSLA` — assay with active recombinant human **`PRKCA`** (`20 mM HEPES pH 7.4, 10 mM MgCl2, 0.5 mM CaCl2, PS/DAG lipid activator, 100 uM ATP`); orthogonal electrophysiological assay: forskolin/PKC-potentiated short-circuit current (`I_sc`) in FRT cells expressing CFTR WT vs. S790C.
   - `TGFBR2 p.Ser198Arg` (`aa 191–205`): WT `VNRQQKLSSTWETGK` vs. Mut `VNRQQKLRSTWETGK` — Dual-Track assay testing BOTH (a) recombinant **`AKT1`** (`25 mM MOPS pH 7.2, 25 mM MgCl2, 100 uM ATP`) / **`PRKCA`** *trans*-phosphorylation AND (b) full-length intracellular TGFBR2 *cis*-autophosphorylation + TGF-beta1-induced SMAD2/3 phosphorylation.
   - `TGFBR1 p.Ser165Leu` (`aa 158–172`): WT `VPNEEDPSLDRPFIS` vs. Mut `VPNEEDPLLDRPFIS` — Dual-Track assay testing BOTH recombinant **`PRKCA`** *trans*-phosphorylation AND TGFBR1/TGFBR2 heterotetramer activation (pSMAD2/3 reporter readout).
2. **Site-Specific Readout & Adjacent-Ser/Thr Caveat:** Both `CFTR` (`T788`, `T791`) and `TGFBR2` (`S199`, `T200`) retain adjacent Ser/Thr residues within `±2 aa`; use **LC-MS/MS phospho-peptide mapping** or phospho-site-specific antibodies (rather than bulk ADP-Glo luminescence alone) to confirm target-site phosphorylation on WT and site-specific ablation on the mutant allele, plus altered downstream channel gating (`CFTR`) or SMAD2/3 signaling (`TGFBR1`/`TGFBR2`) in orthogonal cell assays.
