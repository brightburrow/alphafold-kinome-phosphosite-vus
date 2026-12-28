# Translational Validation Dossier 04 — Neurodevelopmental Chromatin & Neuromuscular Switches (`TCF4`, `SMC3`, `FOXG1`, `HSPB1`)

**BrightBurrow Labs** (`https://brightburrowlabs.com` | `research@brightburrowlabs.com`)  
**Study:** Calibrated AlphaFold Kinome Prioritization of Germline Mendelian Phosphosite-Abolishing VUS (`D05`)  
**Scope:** Preclinical wet-lab molecular hypotheses prioritized for *in vitro* recombinant kinase + peptide / Phos-tag SDS-PAGE assays (non-commercial research use under AlphaFold Kinome `CC BY-NC 4.0`; not clinical diagnoses).

---

## Clinical Rationale
Every single candidate in this four-gene dossier is **completely unannotated in UniProt `MOD_RES` (`UPm = 0`)** and has **zero prior publications or functional assays** across ClinVar PMIDs, PubMed, Europe PMC, OpenAlex, and Met-1/isoform offset checks (`FOXG1` checked at both `T279N` and mouse-homologous `T271N`). Three of four (`TCF4`, `SMC3`, `HSPB1`) are either classified **benign (`AM = 0.209–0.241`)** or **unscored (`AM = NA`)** by AlphaMissense, yet carry top-decile `AFK Very High` trust (`ETD@10 = 3.42–4.19`) and direct human Reactome (`R-HSA-*`) and STRING (`9606`) *in vivo* links (`HSPB1–MAPK14` STRING `0.910`; `FOXG1–AKT1` STRING `0.520`).

## Candidate Specifications

| Gene (UniProt) | ClinVar VUS (Variation ID) | GRCh38 Coord | AFK ETD@10 (Tier) | Top AFK External Kinases (`P`) | 3D pLDDT / RSA | AlphaMissense / CADD | gnomAD v4 | *In Vivo* Context (Human `R-HSA-*` / STRING `9606`) |
|---|---|---|---|---|---|---|---|---|
| **`HSPB1`** (`P04792`) | `NM_001540.5:c.473C>G` `p.Ser158Cys` (`VCV1401746`, 2 subs) | `chr7:76304028:C>G` | `4.19` (`very high`) | `MAPK14` (`0.60`), `MAPK11` (`0.53`), `MAPK13` (`0.47`) | `93.6` / `0.242` | **`NA` (unscored)** / `28.4` | `AC=2` (`5.17e-5` `afr_XX`) | **STRING `MAPK14 0.910`**; `8` human Reactome; AD CMT2F; exposed sHSP beta-strand |
| **`TCF4`** (`P15884`) | `NM_001083962.2:c.1583C>A` `p.Ser528Tyr` (`VCV2833743`, 1 sub) | `chr18:55232575:G>T` | `4.04` (`very high`) | `CSNK2A1` (`0.67`), `CSNK2A3` (`0.63`), `CSNK2A2` (`0.60`) | `40.0` (IDR) / `0.699` | **`0.209` (BS)** / `28.4` | `AC=0` (absent) | Disordered (`466–570`); `14` human Reactome; `CSNK1A1` STRING `0.257`; Pitt-Hopkins |
| **`SMC3`** (`Q9UQE7`) | `NM_005445.4:c.3231T>A` `p.Ser1077Arg` (`VCV2886320`, 1 sub) | `chr10:110602599:T>A` | `3.42` (`very high`) | `CSNK2A1` (`0.57`), `CSNK2A3` (`0.45`), `CSNK1D` (`0.43`) | `34.8` (IDR) / `0.665` | **`0.241` (BS)** / `17.9` | `AC=9` (`9.26e-6` `nfe_XY`) | Disordered (`1059–1090`); STRING `CSNK2A1 0.205`; `6` human Reactome (`Cell Cycle`); CdLS3 |
| **`FOXG1`** (`P55316`) | `NM_005249.5:c.836C>A` `p.Thr279Asn` (`VCV2444695`, 1 sub) | `chr14:28768115:C>A` | `3.18` (`very high`) | `AKT1` (`0.54`), `AKT2` (`0.54`), `AKT3` (`0.52`) | `62.7` (IDR) / `0.542` | `0.773` / `33.0` | `AC=1` (`1.86e-6` `nfe_XY`) | **STRING `AKT1 0.520`**; `4` human Reactome; TLE6-binding region (`249–344`); FOXG1 syndrome |

## Bench-Ready 1-Week Validation Protocol (~$500–$800 / Variant)
1. **Synthetic 15-mer Paired Peptides (WT vs. Mutant):**
   - `HSPB1 p.Ser158Cys` (`aa 151–165`): WT `TQVSSSLSPEGTLTV` vs. Mut `TQVSSSLCPEGTLTV` (classic proline-directed `S-P` p38 MAPK motif!) — assay with active recombinant human **`MAPK14`** (`p38alpha`, `25 mM Tris-HCl pH 7.5, 10 mM MgCl2, 2 mM DTT, 100 uM ATP`). Note: test alongside full-length HSPB1 oligomerization assay given the Cys introduction.
   - `TCF4 p.Ser528Tyr` (`aa 521–535`): WT `ENLQDTKSSEDKKLD` vs. Mut `ENLQDTKYSEDKKLD` (acidic `S-E-D` CK2 consensus!) — assay with active recombinant **`CSNK2A1`** (or CK2 holoenzyme, `20 mM Tris-HCl pH 7.5, 50 mM KCl, 10 mM MgCl2, 100 uM ATP`).
   - `SMC3 p.Ser1077Arg` (`aa 1070–1084`): WT `EGEGSGESERGSGSQ` vs. Mut `EGEGSGERERGSGSQ` (acidic `S-E-R-G` CK2 cluster adjacent to canonical cohesin DNA-damage sites!) — assay with active recombinant **`CSNK2A1`**.
   - `FOXG1 p.Thr279Asn` (`aa 272–286`): WT `KLRRRSTTSRAKLAF` vs. Mut `KLRRRSTNSRAKLAF` (basophilic `R-R-R-X-T-T*` AKT consensus!) — assay with active recombinant **`AKT1`** (`25 mM MOPS pH 7.2, 12.5 mM beta-glycerophosphate, 25 mM MgCl2, 100 uM ATP`), followed by nuclear/cytoplasmic immunofluorescence localization assay in HEK293T / cortical progenitors.
2. **Site-Specific Readout & Adjacent-Ser/Thr Caveat:** Because `TCF4` (`S529`) and `FOXG1` (`S277`, `T278`, `S280`) retain neighboring Ser/Thr residues within `±2 aa` (and `SMC3` has `S1075` at `-2`), use **LC-MS/MS phospho-peptide mapping** (not bulk ADP-Glo luminescence alone) to verify specific phosphorylation of the WT target residue and complete site ablation on the mutant peptide, corroborated by full-length Phos-tag SDS-PAGE in mammalian cells.
