# TFR_Model: A Mouse-Derived 100-Gene Follicular Regulatory T-Cell Program

This repository contains the gene-set files, lookup tables, and analysis scripts accompanying the manuscript:

> **A Mouse-Derived 100-Gene Follicular Regulatory T-Cell Program That Tracks Effector Maturation: Derivation and Evaluation in Mouse and Human Datasets**
> Alos B. Diallo, Cecilia B. Cavazzoni, Jiaoyuan E. Sun, Yunrui Lu, Lucas A. Salas, Brock C. Christensen, Joshua J. Levy, and Peter T. Sage

## Overview

Follicular regulatory T (Tfr) cells control humoral immunity and germinal center responses while sharing substantial transcriptional programming with conventional regulatory T (Treg) and T follicular helper (Tfh) cells. We integrated 65 non-lymph-node mouse bulk RNA-seq profiles using ridge logistic regression and sequential biological filters to define a reproducible 100-gene mouse Tfr program with one-to-one human orthologs:

- **100-gene Tfr program:** 6 canonical core Tfr genes (*Cxcr5*, *Icos*, *Pdcd1*, *Bcl6*, *Ctla4*, *Nrn1*) and 94 model-ranked candidates (45 outside the original labeled gene list, including *Cebpa*, *Il10*, and *Prdm1*).
- **94-gene reduced program:** The 94 model-ranked candidates excluding the six canonical core genes.
- **Canonical marker benchmarks:**
  - *5-gene follicular panel:* `Cxcr5`, `Bcl6`, `Pdcd1`, `Icos`, `Il21`
  - *5-gene regulatory panel:* `Foxp3`, `Il2ra`, `Ctla4`, `Ikzf2`, `Tigit`
  - *10-gene joint panel:* Equally weighted mean of the follicular and regulatory UCell scores

## Recommended Usage

1. **Score alongside canonical markers:** Run the 100-gene program together with the 5-gene follicular and 5-gene regulatory marker panels rather than as a stand-alone identity classifier (especially in human datasets, where population-level rankings depend on comparator activation state and Tfr definition).
2. **Summarize at the biological unit:** Perform statistical inference at the mouse or human donor level rather than treating individual cells as independent replicates.
3. **Practical applications:**
   - Scoring effector-versus-progenitor maturation within populations already identified as regulatory or follicular T cells.
   - Gene-set enrichment or bulk contrast analysis across sorted Tfr, Treg, and Tfh populations.
   - Prioritizing candidate Tfr genes using the per-gene multi-omic evidence table (`cascade_100gene_audit.csv` / Additional file 2).
   - For single-nucleus chromatin accessibility (ATAC-seq), aggregate counts to donor-by-population pseudobulks rather than scoring individual nuclei.

### Quick Start in R (`UCell`)

```r
library(UCell)

# Load mouse or human .gmt gene sets (update path to match release directory)
# Example using the canonical human or mouse symbol list from Table S1
gene_sets <- list(
  Tfr_100 = readLines("gmt/Tfr_100_mouse.txt"), # or parse .gmt directly
  Follicular_5 = c("Cxcr5", "Bcl6", "Pdcd1", "Icos", "Il21"),
  Regulatory_5 = c("Foxp3", "Il2ra", "Ctla4", "Ikzf2", "Tigit")
)

# Score a raw count or TPM matrix (genes x cells/samples)
# Primary setting: maxRank = 1500 (sensitivity check: maxRank = 3000)
scores <- ScoreSignatures_UCell(
  matrix = expr_mat,
  features = gene_sets,
  maxRank = 1500,
  missing_genes = "impute"
)

# Compute the 10-gene joint marker reference
scores <- as.data.frame(scores)
scores$Joint_10 <- 0.5 * (scores$Follicular_5_UCell + scores$Regulatory_5_UCell)
```

*(For human datasets, supply the one-to-one human ortholog `.gmt` and uppercase human symbols: `CXCR5`, `BCL6`, `PDCD1`, `ICOS`, `IL21`, `FOXP3`, `IL2RA`, `CTLA4`, `IKZF2`, `TIGIT`.)*

## Repository Contents

Adjust paths below to match your final tagged release layout before minting the Zenodo archive:

- `gmt/` — Frozen mouse and one-to-one human ortholog gene-set files (`.gmt`) for the 100-gene program, 94-gene reduced program, and canonical marker panels.
- `tables/` — Supporting numerical outputs, including:
  - `cascade_100gene_audit.csv` — Unified per-gene multi-omic evidence table across mouse bulk RNA, human tonsil RNA, Multiome ATAC, CITE-seq, and GTEx whole-blood methylation.
  - `GSE214572_RNA_only_benchmark.csv` — RNA-only sorted human tonsil AUROCs at `maxRank = 1500` and `3000`.
  - `GTEx_38gene_nested_adjustment.csv` — Nested GTEx whole-blood promoter methylation–RNA models (`df = 39, 34, 26, 22`).
  - `single_cell_unit_AUROC.csv` — Per-donor and per-mouse depth-stratified AUROCs.
- `scripts/` — Reproducible R and Python scripts for model derivation, UCell scoring, state-panel permutation benchmarks, Multiome/CITE-seq audits, nested GTEx methylation modeling, and figure generation.

## Public Datasets Analyzed

All external datasets are publicly available under their respective repository access terms:

| Resource | Accession / Reference | Role in Study |
|---|---|---|
| Derivation collection | `TFR_Model` (Clement et al., *Nat Immunol* 2019; Hou et al., *JEM* 2019) | 77 mouse bulk RNA-seq profiles (65 non-lymph-node predictors) |
| External mouse bulk | `GSE132296` (Eschweiler et al., *Nat Immunol* 2021) | 42 sorted CD4+ profiles across OVA/MPLA, OVA/CFA, and PBS |
| Mouse scRNA-seq (state) | `GSE306818` (Lee et al., *Nat Immunol* 2026) | 37,929 T cells across D10 spleen, D24 spleen, and FExDTR lymph node |
| Mouse scRNA-seq (sorted) | `GSE230435` (Feng et al., *JEM* 2024) | Sorted Tfr vs. KLH Tfh benchmark and per-gene detection |
| Mouse scRNA-seq (*Foxp3*) | `GSE216236` (Ke et al., *eLife* 2023) | Four-mouse *Foxp3* transcript detection benchmark |
| Human Tonsil Atlas | Massoni-Badosa et al., *Immunity* 2024 | 16 donors (3' RNA), 6 donors (10x Multiome), 1 eligible CITE-seq donor |
| Sorted human tonsil | `GSE214572` (Le Coz et al., *Sci Immunol* 2023) | 2 donors (`TC174`, `TC341`; 81,420 RNA-QC cells; 9,876 paired CITE-seq Tfr) |
| Whole-blood methylation & RNA | GTEx / `GSE213478` (Oliva et al., *Nat Genet* 2023) & `GSE167998` | 41 matched whole-blood donors and purified-blood CD4+ reference |

## Software Environment

Primary analyses were run in **R 4.6.0** with:
- `glmnet` (5.0)
- `UCell` (2.16.0)
- `edgeR` (4.10.3)
- `limma` (3.68.5)
- `SingleR` (2.14.2)
- `EpiDISH` (2.28.0)
- `DMRcate` (3.8.0)
- `Seurat`

Exact package versions, session info, and random seeds are recorded in the accompanying script logs.

## Funding

This work was supported by the National Institute of Allergy and Infectious Diseases (NIAID) under grant **R01AI153124**.

Authors
--------------------
	Alos Diallo - Department of Immunology, Harvard Medical School
	Cecilia B Cavazzoni - Transplantation Research Center, Renal Division, Brigham and Women's Hospital
  	Jiaoyuan E Sun - Department of Immunology, Harvard Medical School
  	Peter T Sage2 - Transplantation Research Center, Renal Division, Brigham and Women's Hospital
	
  	
Copyright © 2021 the President and Fellows of Harvard College.
 
<img align="left" src="https://github.com/alosdiallo/HMS_Immunology_RNASeq/blob/master/Blavatnikimmunology.jpg">
<img align="left" src="https://github.com/alosdiallo/TFR_Model/blob/main/github_docs/bwh-logo.svg" width="300" height="100"> <br/>


## License

This code is released under the MIT License (see `LICENSE`). Underlying public datasets remain governed by their original repository licenses and data-use agreements.

## Citation

If you use this gene program or code, please cite the archived release and associated manuscript (see `CITATION.cff`):

- **Zenodo archive DOI:** `[INSERT ZENODO VERSION DOI AFTER RELEASE]`
- **Repository:** https://github.com/alosdiallo/TFR_Model
- **Contact:** Peter T. Sage (psage@bwh.harvard.edu)
