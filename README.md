# 6-Gene APOBEC-Related Prognostic Signature for SKCM

This repository contains the Python implementation and processed data for the study: 
**"The Interplay Between APOBEC Family and Autophagy-Related Processes: Implications for Immune Landscape and Prognostic Stratification in Melanoma"**.

## Project Overview
In this study, we developed a robust prognostic signature based on APOBEC family genes using the **Random Survival Forest (RSF)** algorithm. The model was trained on the TCGA-SKCM cohort and validated in an independent external cohort (GSE54467).



## Repository Structure
- `Scripts/`: 
  - `01_RSF_Model_Construction.py`: Core algorithm for gene screening and coefficient calculation.
  - `02_Validation_GSE54467.py`: Script for external cohort data processing and survival analysis.
- `Data/`: 
  - `Table2_Gene_VIMP.csv`: Variable Importance scores from the RSF model.
  - `GSE54467_Validation_Results.csv`: Processed validation data.
- `Figures/`: High-resolution versions of Figure 1 to Figure 8.

## Requirements
To replicate the analysis, the following Python libraries are required:
- `pandas`, `numpy`, `scipy`
- `GEOparse` (for automatic data retrieval)
- `matplotlib`, `seaborn` (for visualization)
- `scikit-survival` or `pysurvival` (for RSF implementation)

## Usage
1. Clone the repository: `git clone https://github.com/haidong9999/SKCM-APOBEC-Signature.git`
2. Run the validation script to generate Figure 8: `python Scripts/02_Validation_GSE54467.py`

## Citation
If you use this code or model in your research, please cite our paper:
*[Insert full citation once published]*