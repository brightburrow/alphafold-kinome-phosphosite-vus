# Bench-Ready Wet-Lab Validation Dossiers: Germline Mendelian Phosphosite-Abolishing VUS

**BrightBurrow Labs** (`https://brightburrowlabs.com` | `research@brightburrowlabs.com`)  
**Permanent Archive (Concept DOI):** [`10.5281/zenodo.25720114`](https://doi.org/10.5281/zenodo.25720114)

> **Non-Commercial Research Notice & Preclinical Scope:** Derived kinase-substrate predictions incorporate **AlphaFold Kinome (`CC BY-NC 4.0`, non-commercial research use only — https://alphafold.ebi.ac.uk/terms)** alongside UniProt (https://www.uniprot.org/help/license) and EPSD (https://epsd.biocuckoo.cn/). Every variant below is a **computational molecular hypothesis prioritized strictly for preclinical experimental validation**, not a clinical diagnosis or ACMG/AMP classification.

Each standalone 1-page dossier compiles GRCh38 coordinates, HGVS, gnomAD v4 all-ancestry allele counts, AlphaFold DB `pLDDT` / Shrake–Rupley 3D `RSA`, AlphaFold Kinome `ETD@10` + Dual-Track *cis*/*trans* kinase probabilities, human STRING (`9606`) / Reactome (`R-HSA-*`) / UniProt concordance, exact WT vs. mutant synthetic peptide sequences, site-resolved LC-MS/MS caveats for multi-S/T peptides, and cellular Phos-tag / phospho-readout protocols:

| Dossier | Highlighted Genes | Clinical Domain (ACMG SF v3.2) | Key Flagship Variants | Candidate Kinase(s) | Recommended 1-Week Bench Assay |
|---|---|---|---|---|---|
| [01_cardiac_sarcomere_TNNI3_TPM1.md](./01_cardiac_sarcomere_TNNI3_TPM1.md) | *TNNI3*, *TPM1* | Hypertrophic Cardiomyopathy (ACMG SF v3.2) | `TNNI3 p.Ser23Phe`, `TNNI3 p.Ser42Phe`, `TPM1 p.Ser283Tyr` | `PRKACB` (PKA), `PRKCB` (PKC), `IKBKB` + CaM-dep. `DAPK1` | Synthetic WT/Mut peptides + site-resolved LC-MS/MS (`S23`/`S24`) + myofibrillar Ca²⁺-sensitivity readout |
| [02_mtor_epilepsy_TSC2_DEPDC5_MTOR.md](./02_mtor_epilepsy_TSC2_DEPDC5_MTOR.md) | *TSC2*, *DEPDC5*, *MTOR* | Tuberous Sclerosis 2 (ACMG SF v3.2); Focal Epilepsy; Smith-Kingsmore | `TSC2 p.Ser939Arg`, `DEPDC5 p.Thr1531Asn`, `MTOR p.Ser1821Asn` | `AKT1` / `AKT3`, `PIM1` / `PIM2` | Synthetic WT/Mut 15-mer peptides + site-resolved LC-MS/MS + HEK293T pS6K1(T389) readout |
| [03_channel_signaling_CFTR_TGFBR1_TGFBR2.md](./03_channel_signaling_CFTR_TGFBR1_TGFBR2.md) | *CFTR*, *TGFBR1*, *TGFBR2* | Cystic Fibrosis; Loeys-Dietz 1/2 (ACMG SF v3.2) | `CFTR p.Ser790Cys`, `TGFBR1 p.Ser165Leu`, `TGFBR2 p.Ser198Arg` | `PRKCA` (PKC), Dual-Track *cis* + `AKT1`/`PRKCA` | Synthetic WT/Mut 15-mer peptides + LC-MS/MS + FRT Ussing short-circuit current / TGF-β1 pSMAD2/3 readout |
| [04_neurodev_neuromuscular_TCF4_SMC3_FOXG1_HSPB1.md](./04_neurodev_neuromuscular_TCF4_SMC3_FOXG1_HSPB1.md) | *TCF4*, *SMC3*, *FOXG1*, *HSPB1* | Pitt-Hopkins; Cornelia de Lange 3; FOXG1 Syndrome; CMT2F | `TCF4 p.Ser528Tyr`, `SMC3 p.Ser1077Arg`, `FOXG1 p.Thr279Asn`, `HSPB1 p.Ser158Cys` | `CSNK2A1` (CK2), `AKT1`, `MAPK14` (p38α) | Synthetic WT/Mut 15-mer peptides + LC-MS/MS + Phos-tag SDS-PAGE / stress-chaperone readout |

All 20 vetted candidates (including the additional 7 variants across *KRT5*, *SQSTM1*, *FLNA*, *RUNX2*, and Tier-2 exploratory *BICD2*, *SLC29A3*, *PCDH19*) are specified with exact peptide sequences and multi-S/T LC-MS/MS caveats in [`../data/bench_validation_specs_20.json`](../data/bench_validation_specs_20.json) and deterministically audited offline by [`../verify.sh`](../verify.sh).
