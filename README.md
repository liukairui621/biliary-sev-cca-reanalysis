# Biliary Extracellular Vesicle Three-Protein Panel Reanalysis

Reproducible R and Python analysis, precision/raw-detection auditing, and publication figure-rendering code accompanying the study:

**Cross-Cohort Transportability Assessment of a Tissue-Derived Three-Protein Biliary Extracellular Vesicle Panel in Cholangiocarcinoma**

## Repository Structure

- `scripts/discovery/` — Multi-omics tissue candidate filtering, five-covariate cholestasis regression (HC3), donor-level single-cell pseudobulk contrasts (`GSE151530`, `GSE138709`), and normal organ background windowing (`HPA v26.0`, `GTEx`).
- `scripts/validation/` — Participant-level deduplication, within-cohort median/MAD standardization, missingness auditing, exact/DeLong ROC inference, exploratory leave-one-out calibration and DCA (`PXD063290`, `PXD020349` / `JPST000893`), surgical `CA19-9`-normal tissue coverage (`Zenodo 7708351`, `OEP001105`), donor pseudobulk stromal dilutions, and zero-leakage cross-cohort transportability, exact Clopper-Pearson operating-point precision, unimputed raw mass-spectrometry detection, and multi-run batch auditing (`transportability_and_raw_detection_audit.py`).
- `scripts/figures/` — Publication figure rendering scripts (`Figure 1`–`Figure 4`) in `R` (`ggplot2`, `patchwork`, `ggdist`, `ggrepel`, `scales`) and pure-vector `Graphical Abstract` composition in Python (`05_compose_graphical_abstract.py`).

## Public Data Accessions

No raw or processed participant-level clinical data are redistributed in this code repository. All analyzed datasets are publicly accessible from their original repositories:
- Tissue proteogenomics: Zenodo `7708351` and NODE `OEP001105` (`FU-iCCA`)
- Single-cell RNA-seq: NCBI GEO `GSE151530` and `GSE138709`
- Human bile small extracellular vesicle proteomics: ProteomeXchange `PXD063290` and `PXD020349` (`jPOST JPST000893`)
- Reference atlases and protein topology: Human Protein Atlas (`v26.0`), GTEx, and UniProt

## Requirements

- Python >= 3.10 (`numpy`, `pandas`, `scipy`, `statsmodels`, `matplotlib`, `Pillow`; plus `librsvg` `rsvg-convert` for vector Graphical Abstract export)
- R >= 4.2 (`ggplot2`, `patchwork`, `ggrepel`, `ggdist`, `scales`)
