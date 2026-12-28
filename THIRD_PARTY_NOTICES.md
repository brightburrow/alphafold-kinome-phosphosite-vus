# Third-Party Data Licenses & Attributions

All original Python analysis, verification, and plotting code in `scripts/` is released under the MIT License (`LICENSE`). Upstream scientific data sources queried during pipeline construction and summarized in frozen `data/` artifacts remain governed by their respective licenses:

1. **AlphaFold Kinome (AFK)** — Google DeepMind, EMBL-EBI, and Francis Crick Institute (Basu et al., 2026, DOI `10.64898/2026.12.10.772706`).
   - **License:** `CC BY-NC 4.0` (**non-commercial research use only**).
   - **Terms:** https://alphafold.ebi.ac.uk/terms
   - **Companion upstream resources referenced by AFK:** UniProt (https://www.uniprot.org/help/license) and EPSD (https://epsd.biocuckoo.cn/).
   - **Derived artifact scope:** All AFK-derived scores (`ETD@10`, `confidence_tier`, `P(k, s)`) included in `data/` inherit non-commercial research-use restrictions (`CC BY-NC 4.0`).

2. **AlphaFold Protein Structure Database (AFDB)** — EMBL-EBI / Google DeepMind (Jumper et al., 2021; Varadi et al., 2024).
   - **Terms:** https://alphafold.ebi.ac.uk/ (`CC BY 4.0`). Per-residue `pLDDT` and Shrake–Rupley 3D solvent accessibility (`SASA`/`RSA`) were computed directly from downloaded AFDB mmCIF models.

3. **UniProtKB / Swiss-Prot** — UniProt Consortium (2023).
   - **License & Terms:** https://www.uniprot.org/help/license and https://www.uniprot.org/help/api_queries (`CC BY 4.0`). Used for canonical human sequences, subcellular localization, transmembrane/topological domain spans, and curated `MOD_RES` / `Mutagenesis` annotations.

4. **ClinVar** — National Center for Biotechnology Information (NCBI).
   - **Terms:** https://www.ncbi.nlm.nih.gov/clinvar/ (public domain / US Government work). Snapshot `variant_summary.txt.gz` SHA-256: `7b4da8d74cd17ae08ea0d03d145b98116afdb540c48df309022e7392c58fe9b2`.

5. **gnomAD v4 (`gnomad_r4`)** — Broad Institute (Chen et al., 2024).
   - **Terms:** https://gnomad.broadinstitute.org/policies and https://gnomad.broadinstitute.org/data#api (`ODbL` / `CC0` aggregate frequencies).

6. **Reactome** — Reactome Knowledgebase (Milacic et al., 2024).
   - **Terms:** https://reactome.org/license and https://reactome.org/cite (`CC0` / `CC BY 4.0`).

7. **STRING v12** — STRING Consortium (Szklarczyk et al., 2023), queried explicitly for *Homo sapiens* (`NCBI TaxID 9606`).
   - **Terms:** https://string-db.org/cgi/access (`CC BY 4.0`).

8. **PubMed / NCBI E-utilities & Europe PMC** — Prior-art literature audits conducted via official wrappers respecting NCBI (https://pubmed.ncbi.nlm.nih.gov/disclaimer/, https://www.ncbi.nlm.nih.gov/home/about/policies/) and Europe PMC (https://europepmc.org/) policies.

9. **dbNSFP / MyVariant.info** — Precomputed `AlphaMissense`, `REVEL`, `ESM1b`, and `CADD` annotations queried for academic benchmarking (`CC BY-NC 4.0` / academic non-commercial use per respective predictor terms).

## Clinical Disclaimer
All findings in this repository are **computational molecular hypotheses prioritized strictly for preclinical wet-lab validation** (e.g., *in vitro* recombinant kinase peptide assays and cellular Phos-tag SDS-PAGE). They are **not** clinical diagnoses, ACMG/AMP variant reclassifications, or medical advice.
