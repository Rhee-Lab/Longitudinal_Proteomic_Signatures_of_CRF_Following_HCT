# Input files

The analysis reads the files below from this folder. They contain patient-level data and are not part of the repository (`input/` is listed in `.gitignore`). Place them here, with the same names and sub-folders, before running `run_all.R`.

| File | Contents | Read by |
|---|---|---|
| `Raw_Olink_NPX_data/CardioTox_CoH_1-4_EXTENDED_NPX_2025-03-17.csv` | Olink Explore NPX data, plates 1-4 | `proteomics_batch_correction_ComBat.R`, `assess_metadata.R` |
| `Raw_Olink_NPX_data/CardioTox_CoH_PM5_EXTENDED_NPX_2025-03-17.csv` | Olink NPX data, plate 5 | same |
| `Raw_Olink_NPX_data/CardioTox_CoH_PM7_8_EXTENDED_NPX_2025-03-17.csv` | Olink NPX data, plates 7-8 | same |
| `Raw_Olink_NPX_data/CardioToxPM9_EXTENDED_NPX_2025-04-01.csv` | Olink NPX data, plate 9 | same |
| `Raw_Olink_NPX_data/CardioToxPM10_6rpt_EXTENDED_NPX_2025-04-02.csv` | Olink NPX data, plate 10 | same |
| `CRESTpfizer_VO2_100125.csv` | CPET VO2peak (mL/kg/min) per patient and visit | `proteomics_batch_correction_ComBat.R` |
| `Patient_data.csv` | Patient metadata (age at HCT, sex, BMI, transplant type) | batch correction, data processing, `assess_metadata.R` |
| `olink_mapped.csv` | Olink assay ID to gene symbol, Entrez ID and UniProt mapping | data processing, GEE, enrichment and plot scripts |
| `CLEAN_Baseline_BIA_03.10.2025.xlsx` | Baseline bioimpedance (PBF, PSMM, LBM; masses in lb) | data processing, bioimpedance regression, LBM sensitivity |
| `Age-predicted_VO2s.xlsx` | Sedentary reference VO2peak by age and sex | `assess_metadata.R` |
| `Baseline_PFT_CPET_Cleaned_SC_032725.xlsx` | Baseline PFT/CPET export (peak RER) | `assess_metadata.R` |
| `Mistry_SASP_75_prots.xlsx` | SASP protein list (Mistry et al., Nat Cell Biol 2026, Supplementary Table 2) | `proteomics_SASP_score_analysis.R` |
| `msigdb_annotations/msigdb_C5_BP.rds` | Cached MSigDB GO:BP (C5:BP) gene sets | enrichment scripts |

The MSigDB cache is optional: if it is missing, `get_msigdb_set()` downloads the GO:BP sets with `msigdbr` and saves them here. Keep the cache to reproduce the published gene sets exactly, since a newer `msigdbr` release can change them.
