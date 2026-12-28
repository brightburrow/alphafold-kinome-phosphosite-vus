# Translational Validation Dossier 02 — mTORC1 / GATOR1 / Tuberin Signaling Switches (`TSC2`, `DEPDC5`, `MTOR`)

**BrightBurrow Labs** (`https://brightburrowlabs.com` | `research@brightburrowlabs.com`)  
**Study:** Calibrated AlphaFold Kinome Prioritization of Germline Mendelian Phosphosite-Abolishing VUS (`D05`)  
**Scope:** Preclinical wet-lab molecular hypotheses prioritized for *in vitro* recombinant kinase + peptide / Phos-tag SDS-PAGE assays (non-commercial research use under AlphaFold Kinome `CC BY-NC 4.0`; not clinical diagnoses).

---

## Clinical Rationale
The PI3K–AKT–TSC2–GATOR1–mTORC1 signaling axis drives **Tuberous Sclerosis Complex 2 (`TSC2`, ACMG SF v3.2)**, **Familial Focal Epilepsy with Variable Foci (`DEPDC5`, GATOR1 complex)**, and **Smith-Kingsmore Syndrome / Focal Cortical Dysplasia (`MTOR`)**. All three germline ClinVar VUS below sit inside **intrinsically disordered regulatory loops (`pLDDT = 31.2–43.2`, `RSA = 0.577–0.854`)**—the exact disordered space excluded by structured-only (`pLDDT >= 70`) screens—and have **zero prior publications or functional assays** on the human missense allele across ClinVar PMIDs, PubMed, Europe PMC, OpenAlex, and Met-1 offset checks. Notably, **`DEPDC5 p.Thr1531Asn` (`AM = 0.092`)** and **`MTOR p.Ser1821Asn` (`AM = 0.120`)** are classified benign by AlphaMissense and unannotated in UniProt `MOD_RES`.

## Candidate Specifications

| Gene (UniProt) | ClinVar VUS (Variation ID) | GRCh38 Coord | AFK ETD@10 (Tier) | Top AFK External Kinases (`P`) | 3D pLDDT / RSA | AlphaMissense / CADD | gnomAD v4 | *In Vivo* Context (Human `R-HSA-*` / STRING `9606`) |
|---|---|---|---|---|---|---|---|---|
| **`TSC2`** (`P49815`) | `NM_000548.5:c.2817T>A` `p.Ser939Arg` (`VCV1510709`, 1 sub) | `chr16:2076565:T>A` | `3.24` (`very high`) | `AKT1` (`0.59`), `AKT2` (`0.57`), `AKT3` (`0.56`) | `31.2` (IDR) / `0.577` | `0.998` / `21.2` | `AC=0` (absent) | **STRING `AKT1 0.990`**; UniProt `MOD_RES` (`AKT1`) & `Mutagenesis`; `18` human Reactome (`PIP3 activates AKT signaling`) |
| **`DEPDC5`** (`O75140`) | `NM_001242896.3:c.4592C>A` `p.Thr1531Asn` (`VCV1063350`, 2 subs) | `chr22:31906277:C>A` | `3.41` (`very high`) | `AKT1` (`0.50`), `AKT2` (`0.50`), `AKT3` (`0.47`) | `38.0` (IDR) / `0.854` | **`0.092` (BS)** / `24.7` | `AC=2` (`5.17e-5` `afr_XX`) | **STRING `AKT3 0.517` / `AKT1 0.340`**; `2` human Reactome (`Cellular responses to stress/stimuli`); **UniProt `MOD_RES = 0`**; highest RSA in shortlist |
| **`MTOR`** (`P42345`) | `NM_004958.4:c.5462G>A` `p.Ser1821Asn` (`VCV4873640`, 1 sub) | `chr1:11130680:C>T` | `3.32` (`very high`) | `PIM2` (`0.53`), `PIM1` (`0.52`), `PIM3` (`0.51`) | `43.2` (IDR) / `0.590` | **`0.120` (BS)** / `21.9` | `AC=1` (`4.56e-5` `sas_XX`) | **STRING `PIM2 0.394`** (`CHEK1 0.763`); disordered FAT loop (`1812–1867`); **UniProt `MOD_RES = 0`** |

## Bench-Ready 1-Week Validation Protocol (~$500–$800 / Variant)
1. **Synthetic 15-mer Paired Peptides (WT vs. Mutant):**
   - `TSC2 p.Ser939Arg` (`aa 932–946`): WT `SFRARSTSLNERPKS` vs. Mut `SFRARSTRLNERPKS` — assay with active recombinant human **`AKT1`** (`25 mM MOPS pH 7.2, 12.5 mM beta-glycerophosphate, 25 mM MgCl2, 100 uM ATP`). Orthogonal cellular check: insulin/IGF-1 stimulation in HEK293T expressing FLAG-TSC2 WT vs. S939R with anti-pSer939-TSC2 and downstream pThr389-S6K1 readout (note: because `S939R` abolishes inhibitory AKT1 phosphorylation, test both loss of 14-3-3 binding and altered Rheb-GAP regulation).
   - `DEPDC5 p.Thr1531Asn` (`aa 1524–1538`): WT `QRRRRNSTSSTNQNM` vs. Mut `QRRRRNSNSSTNQNM` (classic `RXRXXT*` basophilic AKT consensus!) — assay with active recombinant **`AKT1`** and **`AKT3`** (brain-enriched paralog, STRING `0.517`). Orthogonal cellular check: Phos-tag SDS-PAGE of HA-DEPDC5 WT vs. T1531N ± MK-2206 (AKT inhibitor) in HEK293T / primary cortical neurons.
   - `MTOR p.Ser1821Asn` (`aa 1814–1828`): WT `KKKLRHASGANITNA` vs. Mut `KKKLRHANGANITNA` (classic `K/R-X-R-X-X-S*` PIM consensus!) — because `PIM2` is hematopoietic-enriched, test broadly expressed **`PIM1`** (`P = 0.52`) alongside **`PIM2`** (`P = 0.53`) in `25 mM MOPS pH 7.2, 10 mM MgCl2, 1 mM DTT, 100 uM ATP`.
2. **Site-Specific Readout & Adjacent-Ser/Thr Caveat:** Both `TSC2` (`S937`, `T938`) and `DEPDC5` (`S1530`, `S1532`, `S1533`) carry adjacent Ser/Thr residues within `±2 aa`; use **LC-MS/MS phospho-peptide site mapping** or phospho-site-specific antibodies (rather than bulk ADP-Glo luminescence alone) to confirm target-site phosphorylation on WT and complete ablation at position `939`/`1531` on mutant, corroborated by full-length Phos-tag SDS-PAGE in mammalian cells.
