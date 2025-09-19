# ews-signatures
This repository contains all data and code associated with "Leveraging Experimental Evolution to Extract Predictive Collateral Drug Response Signatures in Ewings Sarcoma".

## Script Descriptions

### 1. vdc-ec_drc_analysis.Rmd
- Reformat and normalize data for all replicates, one cycle at a time
- Calculate EC50s and IC50s

### 2. collateral_screen_analysis.Rmd
- Reformat and normalize data for all replicates, one cycle at a time

### 3. vdc-ec_over_time.Rmd
- Calculate changes in EC50s as deltas and fold-changes relative to treatment-naive (t=0)
- Create plots for Figure 1C and 1D

### 4. collateral_over_time.Rmd
- Calculate AUCs and changes in them as deltas and fold-change relative to treatment-naive (t=0)
- Create plots for Figures 2, 3, and S2

### 5. seq_analysis.Rmd
- Reformat and normalize RNAseq count matrix
- Differential expression analysis and gene-set enrichment analysis between treatmen-naive (t=0) and resistant replicates (t=10)
- Create plot for Figure S1

### 6. signature_5fcv.Rmd
- 5-fold cross-validation of differential expression analysis to extract collateral sensitivity signatures

### 7. sig_trimming.Rmd
- Trim signatures extracted from script 6m, using t-test, Cliff's delta, and elastic net

### 8. model_sigs.Rmd
- Use signature genes as predictors in various statistical models
- Assess the fitted models' accuracy using leave-one-out cross-validation
- Create plots for Figures 5, 6, and S5-8

### 9. sig_validation.Rmd
- Quantify signature performance in external dataset from a pilot experiment using the A673 cell line
- Create plot for Figure 7

### hill_fit.R
- Function for filling a 4-parameter log-logistic (Hill) curve to the VDC and EC drug response data




