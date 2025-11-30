# Reproducibility Package: Image-derived Prognostic Score (IPS)

This repository provides the complete code, trained model, and data files to fully reproduce the Ridge regression-based Image-derived Prognostic Score (IPS) exactly as described in our manuscript.

## Final IPS calculation formula  
(identical to Table 2 in the main text)

IPS = (−0.305 × resnet1524)
    + (−0.277 × resnet1517)
    + (−0.244 × resnet954)
    + ( 0.211 × resnet1363)
    + (−0.086 × resnet1658)
    + (−0.042 × resnet1587)
    + (−0.036 × SD_BBMinX)
    + (−0.034 × SD_Loc_MIx_H)
    + (−0.034 × SD_BBMaxX)

## Repository contents
- IPS_RidgeCox_FinalModel.R       → Complete, bug-free R script (run from start to finish)
- Final_Ridge_Model.rds           → Trained Ridge Cox model at λmin
- Table2_Coefficients.csv         → Exact 9 features and Ridge coefficients (identical to manuscript Table 2)
- risk_training_cohort.txt        → IPS scores and high/low risk groups for the training cohort
- risk_validation_cohort.txt      → IPS scores and high/low risk groups for the validation cohort
- sessionInfo.txt                 → R and package versions for full reproducibility

## Quick reproduction (< 2 minutes)
1. R version ≥ 4.2.0  
2. Install required packages:
   install.packages(c("glmnet","survival","survminer","timeROC","ggplot2","ggsci","dplyr"))
3. Run the script IPS_RidgeCox_FinalModel.R  
   → Reproduces the exact coefficients, IPS values, risk stratification, Kaplan–Meier p-values, and time-dependent AUCs reported in the manuscript.

The random seed is fixed with set.seed(2021) to guarantee the identical 7:3 training/validation split described in the paper.

