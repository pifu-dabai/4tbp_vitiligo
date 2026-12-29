# 4-tBP-associated vitiligo: computational AOP framework

## Overview

This repository supports the computational study:

> **Salmon Module–Guided Prioritization of Four Melanogenesis-Related Genes in a Systems Toxicology Analysis Linking 4-tert-Butylphenol Exposure to Vitiligo**

The study integrates bulk and single-cell transcriptomic analyses, ensemble machine learning, immune-cell deconvolution, molecular docking, and 100-ns molecular dynamics simulations to construct a putative adverse outcome pathway (AOP) linking predicted 4-tert-butylphenol (4-tBP) interactions with melanocyte dysfunction and immune microenvironment alterations in vitiligo. No new experimental data were generated.

## Current repository contents

**The current release contains the machine-learning code only**, under [`02_machine_learning/`](02_machine_learning/). It includes:

- expression-matrix preparation, ComBat batch correction, and core-gene splitting;
- the 127-configuration supervised machine-learning grid;
- discovery-cohort 5-fold cross-validation and independent external validation;
- SHAP interpretation of the selected model.

| Analysis module | Status in this repository |
|---|---|
| Bulk transcriptomics (DEG, WGCNA, target intersection, enrichment) | Not included in this release |
| Ensemble machine learning (127 configurations) and SHAP | Included in `02_machine_learning/` |
| Immune deconvolution | Not included in this release |
| Single-cell RNA-seq processing and trajectory analysis | Not included in this release |
| Molecular docking and molecular dynamics | Not included in this release |
| Figure-generation scripts | Not included in this release |

Raw expression matrices, fitted model objects, SHAP result tables, and PDF figures are not stored in the repository. Public data sources are listed below and in the manuscript's Data Availability statement.

## Repository layout

```text
.
├── README.md
├── LICENSE
├── CITATION.cff
├── .gitignore
└── 02_machine_learning/
    ├── README.md
    ├── install_packages.R
    ├── 00_prepare_data.R
    ├── 01_train_models.R
    ├── 02_run_shap.R
    ├── model_configurations.tsv
    ├── data/
    │   └── README.md
    └── R/
        ├── utils.R
        └── models.R
```

## Data sources

- Bulk discovery cohorts: GEO `GSE65127`, `GSE53146`, `GSE75819`.
- Bulk external-validation cohort: GEO `GSE205751`.
- Single-cell cohorts: GEO `GSE298871`, `GSE203262`; NGDC `PRJCA006797/OMIX691`.
- Chemical structure: PubChem CID `7393`.
- Protein structures: AlphaFold `P14679` (TYR), `P16519` (PCSK2), `P10721` (KIT); PDB `5M8O` (TYRP1).

Download the required public datasets from their original repositories and place local copies in the untracked `02_machine_learning/data/` directory.

## Quick start: machine learning

```bash
cd 02_machine_learning
Rscript install_packages.R

Rscript 00_prepare_data.R \
  --input-dir data/expression \
  --genes data/core_genes.txt \
  --output-dir data

Rscript 01_train_models.R \
  --train data/train.csv \
  --test data/test.csv \
  --methods model_configurations.tsv \
  --output-dir results

Rscript 02_run_shap.R \
  --results-dir results \
  --output-dir results/shap
```

See [`02_machine_learning/README.md`](02_machine_learning/README.md) for input formats, options, outputs, and implementation notes.

## Reproducibility notes

The refactored machine-learning code removes hard-coded local paths, does not add Gaussian noise to training or test data, applies scaling and feature selection inside each cross-validation fold, uses training-only parameters for external validation, and computes SHAP values from the selected final model. These corrections can change exact AUC and SHAP values relative to older local outputs. Re-run the scripts before using this repository as the source of a reported numerical result.

## Code and data availability

The current repository contains the machine-learning code only. Other analysis modules and molecular-simulation input files are not deposited in this release; the manuscript's Code Availability and Data Availability statements should be checked against the release version before submission. No Zenodo DOI has been minted for this repository yet.

## Citation

Manuscript citation details are pending acceptance/publication. Until then, cite the manuscript title above and the repository URL:

`https://github.com/pifu-dabai/4tbp_vitiligo`

## Contact

Corresponding author: Shanshan Li, Department of Dermatology and Venereology, First Hospital of Jilin University, Changchun, China. Email: `lishans@jlu.edu.cn`.

For code issues, please open a GitHub issue.

## License

See [`LICENSE`](LICENSE). No permission for reuse or redistribution is granted until the authors specify a license.