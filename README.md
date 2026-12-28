# Longitudinal Proteomic Signatures of Cardiorespiratory Fitness Following Hematopoietic Cell Transplantation

 - Associated Publication: (to be filled upon publication)
 - Authors: June-Wha Rhee MD<sup>1</sup>, Lazarina Butkovich PhD<sup>1</sup>, Kavya Achanta PhD<sup>1</sup>, Emma Grigorian<sup>2</sup>, Alysia Bosworth<sup>2</sup>, Sophia Albanese<sup>2</sup>, Alex Flores<sup>2</sup>, Caitlyn Estrada<sup>2</sup>, Mareen Kassabian<sup>2</sup>, Meagan Echevarria MPH<sup>2</sup>, Lanie Lindenfeld MA<sup>2</sup>, Xinyi Du MPH<sup>2</sup>, Congying Xia MD PhD <sup>3,4</sup>, Craig Hyde PhD<sup>5</sup>, Cheryl Keogh-Tow PhD<sup>5</sup>, Cassandra Tierney PhD<sup>5</sup>, Jaron Arbet PhD<sup>2</sup>, Kyuwan Lee PhD<sup>6</sup>, Faizi Jamal MD<sup>1</sup>, F. Lennie Wong PhD<sup>2</sup>, Ryotaro Nakamura MD<sup>8</sup>, James Januzzi, MD<sup>7</sup>, Yun Rose Li<sup>9</sup>, Lee Jones PhD<sup>2</sup>, Bonnie Ky MD, MSCE<sup>3,4</sup>, Raja Mangipudy PhD<sup>5</sup>, Saro Armenian DO MPH<sup>2,x</sup>, Vishal Vaidya PhD <sup>5,x<sup> 
 - Affiliations:
    - <sup>1</sup> Department of Medicine, City of Hope Comprehensive Cancer Center, Duarte, CA 
    - <sup>2</sup> Department of Population Sciences, Beckman Research Institute of the City of Hope, Duarte, CA
    - <sup>3</sup> Division of Cardiology, Department of Medicine, Perelman School of Medicine, University of Pennsylvania, Philadelphia, PA 
    - <sup>4</sup> Thalheimer Center for Cardio-Oncology, Abramson Cancer Center, Perelman School of Medicine at the University of Pennsylvania, Philadelphia, PA 
    - <sup>5</sup> Pfizer Research and Development, 1 Portland Street, Cambridge, MA 
    - <sup>6</sup> Department of Kinesiology and Sports Studies, Ewha Womans University, Seoul, South Korea 
    - <sup>7</sup> Division of Cardiology, Department of Medicine, Massachusetts General Hospital, Boston 
    - <sup>8</sup> Department of Hematology & Hematopoietic Cell Transplantation, City of Hope Comprehensive Cancer Center, Duarte, CA 
    - <sup>9</sup> Department of Radiation Oncology, City of Hope Comprehensive Cancer Center, Duarte, CA 
    - <sup>x</sup> Co-Corresponding Authors

 - GitHub repository author: Lazarina Butkovich, PhD

## Study Overview
(to be filled upon publication)

This repository contains the code for the proteomic analyses of the manuscript. It covers Olink proteomics batch correction and processing, cohort description, generalized estimating equation (GEE) models relating protein levels to VO<sub>2peak</sub> at Baseline, 6 months and 12 months after HCT (per-visit slopes and a within/between-patient decomposition), GSEA (gene set enrichment analysis) on GO:BP (gene ontology, biological processes) gene sets, Baseline bioimpedance regressions, a VO<sub>2peak</sub> per kg lean body mass sensitivity analysis and a SASP (senescence-associated secretory phenotype) protein score. Every figure panel made in R is produced by `run_all.R` (Fig 1A and Fig 6 were drawn in BioRender).

## Repository Setup
- This repository uses [renv](https://rstudio.github.io/renv/articles/renv.html) as the R package manager. Package versions are recorded in `renv.lock`, so the project environment can be reproduced on another machine (developed on Windows with R 4.5.2).
- Clone the repository:
```
git clone https://github.com/Rhee-Lab/Longitudinal_Proteomic_Signatures_of_CRF_Following_HCT.git
cd Longitudinal_Proteomic_Signatures_of_CRF_Following_HCT
```
- Install renv, then restore the project environment from `renv.lock`:
```
install.packages("renv")
renv::restore()
renv::status()
```
- Plots use the Roboto font from Google Fonts (`sysfonts::font_add_google()`), so an internet connection is needed when the scripts start.

## Input Data
The input files contain patient-level data and are not included in this repository (contact the corresponding authors). Place the input files in `input/` as listed in [input/README.md](input/README.md).

## Running the Workflow
From the repository root:
```
Rscript run_all.R
```
`run_all.R` runs every step in order and writes all results to `output/`. Settings (covariates, filtering cutoffs, GEE working correlation, curated pathway lists for the manuscript plots) are in `config.R`; shared functions are in `common_functions.R`.

| Step | Script | Output folder(s) in `output/` |
|---|---|---|
| 1. Limit-of-detection (LOD) filtering and ComBat batch correction across Olink plates; mean NPX (normalized expression level) of replicate samples | `proteomics_scripts/proteomics_batch_correction_ComBat.R` | `batch_correction_output/` |
| 2. Data processing (missingness and low-variance filters, delta VO<sub>2peak</sub>, QC plots, PCA, bioimpedance correlations), for all patients and per transplant type | `proteomics_scripts/proteomics_data_processing.R` | `proteomics_data_processing/`, `ALLO_...`, `AUTO_...` |
| 3. Cohort description: sample coverage, Baseline and change in VO<sub>2peak</sub>, % of sedentary predicted VO<sub>2peak</sub>, Baseline peak RER (respiratory exchange ratio) | `assess_metadata.R` | `assess_metadata/` |
| 4. Per-visit GEE (protein NPX vs VO<sub>2peak</sub> at each visit), GSEA GO:BP and plots | `proteomics_scripts/VO2peak_longitudinal_model_scripts/proteomics_longitudinal_model*.R` | `proteomics_longitudinal_model*_adj_HCTtype_x_visit/` (all patients), `ALLO_proteomics_longitudinal_model*/`, `AUTO_...` |
| 5. Within/between-patient GEE, GSEA GO:BP and plots | `proteomics_longitudinal_wb_model.R` with the enrichment and plot scripts of step 4 | `proteomics_longitudinal_wb_model*_adj_HCTtype_x_visit/`, `ALLO_proteomics_longitudinal_wb_model*/`, `AUTO_...` |
| 6. Baseline proteins vs bioimpedance percent body fat (PBF) and percent skeletal muscle mass (PSMM), linear regression and GSEA | `proteomics_scripts/bioimpedance_linear_regression_scripts/` | `prot_bioimp_linear_regression*/` |
| 7. Baseline VO<sub>2peak</sub> per kg lean body mass sensitivity | `proteomics_scripts/VO2peak_LBM_sensitivity_scripts/` | `prot_LBM_sens*/` |
| 8. SASP protein score (PC1 and PC2 of the SASP proteins) vs VO<sub>2peak</sub> with both GEE models | `proteomics_scripts/proteomics_SASP_score_analysis.R` | `proteomics_senescence_score_analysis/` |

GEE models of all patients are adjusted for transplant type x visit (`TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit`); the allogeneic (ALLO) and autologous (AUTO) strata are not. All models adjust for age at HCT and sex. Step 4 runs for all patients first, because the ALLO and AUTO heatmaps plot the proteins significant in the all-patient model.

Package citations: `Rscript fetch_all_renv_lock_citations.R` writes `output/renv_lockfile_citations.txt`.