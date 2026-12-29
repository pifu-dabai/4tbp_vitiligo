# 02_machine_learning

This directory contains the machine-learning component of the 4-tert-butylphenol
(4-tBP) / vitiligo computational study. It covers data preparation, the
127-configuration supervised machine-learning grid, external validation, and
SHAP interpretation. Raw expression matrices, fitted model objects, and result
figures are not stored in the repository.

## Files

| File | Purpose |
|---|---|
| `00_prepare_data.R` | Combine expression CSV files, run ComBat, select the core-gene panel, split discovery/external samples, and write `train.csv` / `test.csv`. |
| `01_train_models.R` | Fit and evaluate all 127 model configurations with discovery-only 5-fold cross-validation and external cohort validation. |
| `02_run_shap.R` | Compute and plot SHAP values for the best discovery-cohort model. |
| `install_packages.R` | Install the R/Bioconductor packages used by the workflow. |
| `model_configurations.tsv` | The 127 model configurations. Components before the final `+` are feature selectors; the last component is the final classifier. |
| `R/utils.R` | CLI, scaling, probability extraction, and AUC helpers. |
| `R/models.R` | Base-learner implementations (`Run*`), variable extraction, and prediction functions. |

## Requirements

- R >= 4.3
- Packages listed in `install_packages.R` (`limma`, `sva`, `glmnet`, `e1071`,
  `caret`, `MASS`, `mboost`, `plsRglm`, `randomForestSRC`, `gbm`, `xgboost`,
  `pROC`, `kernelshap`, `shapviz`, `ggplot2`, `pheatmap`, `RColorBrewer`).

Install packages from the `02_machine_learning` directory:

```bash
Rscript install_packages.R
```

## Input format

Expression CSVs used by `00_prepare_data.R` must have:

- first column: gene symbols;
- remaining columns: samples;
- sample names ending in a recognised group suffix (`_control`, `_con`, `_case`,
  `_vitiligo`, `_lesional`, or their documented equivalents).

Place files in `data/expression/`. By default, samples whose combined name starts
with `batch_corrected_data_` are assigned to the discovery set; all remaining
samples are assigned to external validation. Use `--train-regex` to change this
rule. The discovery prefix comes from the input CSV filename; for example,
`batch_corrected_data.csv` produces sample IDs beginning with
`batch_corrected_data_`.

A one-column gene list (for example, `data/core_genes.txt`) is required. A first
line named `Gene` is accepted and ignored.

The prepared `train.csv` and `test.csv` tables have the form:

```text
id,<gene1>,<gene2>,...,Type
```

`Type = 1` denotes vitiligo/case and `Type = 0` denotes control.

## Run

Run from `02_machine_learning`:

```bash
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

Use `--no-combat` for `00_prepare_data.R` only when expression matrices are
already batch-corrected. Use `--cv-folds`, `--seed`, and `--min-var` to change
the cross-validation and feature-selection settings.

## Outputs

`01_train_models.R` writes to `results/`:

- `model_metrics.tsv`: cross-validated and external-cohort AUCs per model;
- `model.AUCmatrix.tsv`: AUC matrix for plotting;
- `model.genes.tsv`: genes retained by each successful configuration;
- `model.MLmodel.rds`: fitted models;
- `preprocessing.rds`: training-only centering/scaling parameters and scaled data;
- `model.riskMatrix.tsv`, `model.classMatrix.tsv`: sample-level predictions;
- `model_failures.tsv`: configurations that failed and the reason;
- `best_model.txt`: best configuration by mean discovery 5-fold CV AUC.

`02_run_shap.R` writes SHAP CSVs and PDFs to `results/shap/`.

## Implementation notes

The repository code differs from the original working scripts in several
reproducibility-critical places:

1. Hard-coded Windows paths are replaced by CLI arguments.
2. Gaussian noise is not added to training or test matrices. The original script
   added `sd = 0.01` noise to both matrices, which changes test-set prediction
   and is not described in the manuscript methods.
3. SVM probability extraction now uses the positive-class probability rather
   than coercing the full probability matrix to a numeric vector.
4. Chains such as `Stepglm [both] + RF + NaiveBayes` are treated as sequential
   selectors followed by the final classifier, instead of silently dropping the
   third component.
5. Cross-validation performs scaling and feature selection inside each training
   fold; external validation is transformed using training-only parameters.
6. SHAP is computed for the selected final model on the discovery data; the
   original SHAP script re-split the data 70/30, trained five unrelated models,
   and mixed `Case` and `Treatment` labels.

These corrections can change exact AUC and SHAP values relative to older local
outputs. Re-run the scripts before using the repository as the source of a
reported numerical result.