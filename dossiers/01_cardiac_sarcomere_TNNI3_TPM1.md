# Translational Validation Dossier 01 — Cardiac Sarcomere Phosphosite Switches (`TNNI3`, `TPM1`)

**BrightBurrow Labs** (`https://brightburrowlabs.com` | `research@brightburrowlabs.com`)  
**Study:** Calibrated AlphaFold Kinome Prioritization of Germline Mendelian Phosphosite-Abolishing VUS (`D06`)  
**Scope:** Preclinical wet-lab molecular hypotheses prioritized for *in vitro* recombinant kinase + peptide / Phos-tag SDS-PAGE assays (non-commercial research use under AlphaFold Kinome `CC BY-NC 4.0`; not clinical diagnoses).

---

## Clinical Rationale
Both **`TNNI3`** (Hypertrophic Cardiomyopathy 7, OMIM #613690) and **`TPM1`** (Hypertrophic Cardiomyopathy 3, OMIM #115196) are **ACMG SF v3.2 actionable hereditary cardiomyopathy genes** where cardiac contractility, Ca2+ sensitivity, and lusitropic relaxation are directly gated by Ser/Thr phosphorylation switches. All three germline ClinVar VUS below directly abolish experimentally verified UniProt `MOD_RES` cardiac phosphosites, are **completely absent from gnomAD v4 (`AC = 0` across >800,000 individuals)**, have **zero prior functional assays or clinical case publications** across ClinVar PMIDs, PubMed, Europe PMC Open Access full text, OpenAlex, and initiator-Met-1 offset (`S22`/`S41`/`S282`) queries, and sit on solvent-exposed surfaces (`RSA = 0.448–0.628`) in AlphaFold DB models.

## Candidate Specifications

| Gene (UniProt) | ClinVar VUS (Variation ID) | GRCh38 Coord | AFK ETD@10 (Tier) | Top AFK External Kinases (`P`) | 3D pLDDT / RSA | AlphaMissense / CADD | gnomAD v4 | *In Vivo* Context |
|---|---|---|---|---|---|---|---|---|
| **`TNNI3`** (`P19429`) | `NM_000363.5:c.125C>T` `p.Ser42Phe` (`VCV935022`, 3 subs) | `chr19:55156628:G>A` | `3.76` (`very high`) | `PRKCB` (`0.49`), `PRKCA` (`0.48`), `PRKCD` (`0.47`) | `91.2` / `0.448` | `0.952` / `32.0` | `AC=0` (absent) | UniProt `MOD_RES` (PKC/PRKCE); TNC-binding helix (`32–79`); STRING `PRKCA 0.198` |
| **`TNNI3`** (`P19429`) | `NM_000363.5:c.68C>T` `p.Ser23Phe` (`VCV4756663`, 1 sub) | `chr19:55157090:G>A` | `3.36` (`very high`) | `PRKACB` (`0.46`), `PRKACA` (`0.45`), `PRKG1` (`0.42`) | `49.6` (IDR) / `0.628` | `0.873` / `25.7` | `AC=0` (absent) | UniProt `MOD_RES` (PKA/PRKD1); disordered N-tail (`1–43`); **STRING `PRKACB 0.952`** |
| **`TPM1`** (`P09493`) | `NM_001018005.2:c.848C>A` `p.Ser283Tyr` (`VCV4865887`, 1 sub) | `chr15:63064139:C>A` | `3.24` (`very high`) | `IKBKB` (`0.52`), `CHUK` (`0.47`); note UniProt `DAPK1` | `49.0` (IDR) / `0.510` | `NA` (unscored) / `27.0` | `AC=0` (absent) | UniProt `MOD_RES` + `Mutagenesis` (head-to-tail actin polymerization); heart-enriched `IKBKB` |

## Bench-Ready 1-Week Validation Protocol (~$500–$800 / Variant)
1. **Synthetic Paired Peptides (WT vs. Mutant, N-terminal biotin or unmodified for ADP-Glo / LC-MS/MS):**
   - `TNNI3 p.Ser42Phe` (`aa 35–49`, 15-mer): WT `AKKKSKISASRKLQL` vs. Mut `AKKKSKIFASRKLQL` — assay with active recombinant human **`PRKCB`** / **`PRKCA`** (`20 mM HEPES pH 7.4, 10 mM MgCl2, 0.5 mM CaCl2, PS/DAG lipid activator, 100 uM ATP`).
   - `TNNI3 p.Ser23Phe` (`aa 16–30`, 15-mer): WT `PAPIRRRSSNYRAYA` vs. Mut `PAPIRRRFSNYRAYA` — assay with active recombinant human **`PRKACA`** / **`PRKACB`** (`40 mM Tris-HCl pH 7.4, 20 mM MgCl2, 0.1 mg/mL BSA, 100 uM ATP`). Note: monitor both mono- (`pS24`) and bis-phosphorylation (`pS23/pS24`) by Phos-tag or MS since `Ser24` remains adjacent.
   - `TPM1 p.Ser283Tyr` (C-terminal `aa 276–284` `HALNDMTSI` vs. `HALNDMTYI`, or N-extended 15-mer `aa 270–284` verified against UniProt `P09493`: WT `ISEELDHALNDMTSI` vs. Mut `ISEELDHALNDMTYI`): run **parallel two-arm kinase test** using (a) AFK #1 **`IKBKB`** (`25 mM Tris-HCl pH 7.5, 10 mM MgCl2, 2 mM DTT, 100 uM ATP`) AND (b) Ca2+/calmodulin-activated **`DAPK1`** (UniProt physiological kinase whose obligate calmodulin cofactor is unmodeled by monomeric AFK; AFK rank #179, `P = 0.01`).
2. **Orthogonal Readout & Success Criterion:** `>=5-fold` phosphorylation signal on WT peptide over no-kinase blank with `>=80%` loss on mutant allele (or loss of bis-phosphorylated band for `TNNI3 S23F`), followed by full-length Phos-tag SDS-PAGE / anti-pSer23/24-cTnI immunoblotting in neonatal rat or hiPSC-derived cardiomyocytes.
