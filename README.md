# Biliary Extracellular Vesicle Three-Protein Panel Reanalysis

Reproducible R and Python analysis and figure-rendering code accompanying the study:

**Within-Cohort Discrimination Boundaries of a Three-Protein Biliary Extracellular Vesicle Panel Across Calculous and Sclerosing Biliary Strictures**

## Repository Structure

- `scripts/discovery/` — Multi-omics tissue candidate filtering, five-covariate cholestasis regression (HC3), donor-level single-cell pseudobulk contrasts (`GSE151530`, `GSE138709`), and normal organ background windowing (`HPA v26.0`, `GTEx`).
- `scripts/validation/` — Participant-level deduplication, within-cohort median/MAD standardization, missingness auditing, exact/DeLong ROC inference, leave-one-out calibration/DCA (`PXD063290`, `PXD020349` / `JPST000893`), surgical `CA19-9`-normal tissue coverage (`Zenodo 7708351`, `OEP001105`), donor pseudobulk stromal dilutions, and pre-assay `Cellosaurus`/`DepMap`/`UniProt` screening.
- `scripts/figures/` — Publication figure rendering scripts (`Figure 1`–`Figure 4`) in `R` (`ggplot2`, `patchwork`, `ggdist`, `ggforce`).

## Public Data Accessions

No raw or processed participant-level clinical data are redistributed in this code repository. All analyzed datasets are publicly accessible from their original repositories:
- Tissue proteogenomics: Zenodo `7708351` and NODE `OEP001105` (`FU-iCCA`)
- Single-cell RNA-seq: NCBI GEO `GSE151530` and `GSE138709`
- Human bile small extracellular vesicle proteomics: ProteomeXchange `PXD063290` and `PXD020349` (`jPOST JPST000893`)
- Reference atlases and registries: Human Protein Atlas (`v26.0`), GTEx, Broad DepMap (`24Q4` CRISPR Chronos), Cellosaurus/ICLAC, and UniProt

## Requirements

- Python >= 3.10 (`numpy`, `pandas`, `scipy`, `statsmodels`)
- R >= 4.2 (`ggplot2`, `patchwork`, `ggrepel`, `ggdist`, `ggforce`, `scales`)
