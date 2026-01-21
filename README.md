Habitat–Clin–ctDNA Prognostic Model
Minimal Inference Assets for External Validation

This repository provides a minimal set of model assets required to apply the finalized Habitat–Clinical–ctDNA Cox model to new patient data.
It is intended to support transparent inference and external validation, while strictly avoiding the release of any patient-level data or training cohorts.

1. Scope and Design Philosophy

The goal of this repository is not to reproduce the full training pipeline, but to enable:

Application of the fixed, pooled Habitat–Clin–ctDNA model

Recalculation of linear predictors (risk scores)

Estimation of absolute recurrence risk at clinically relevant time points.

2. Repository Structure
.
├── assets/
│   ├── baseline_survival_1y2y3y.csv
│   ├── final_top3clusters_full_coxph_coefficients_perH.csv
│   ├── Hab_ctDNA_Clin_full_cox_components_summary.csv
│   └── Top3_clusters_terms_perH.txt
│
├── inference.R
└── README.md

3. Description of Provided Assets

All files in assets/ contain model-level parameters only and no individual patient information.

3.1 Habitat radiomics components

Top3_clusters_terms_perH.txt
Lists the three habitat cluster scores selected during model development and used for inference.

final_top3clusters_full_coxph_coefficients_perH.csv
Cox proportional hazards coefficients (log-HR) for the selected habitat cluster scores, refit on the full dataset for interpretability and inference.

3.2 Multimodal fusion weights

Hab_ctDNA_Clin_full_cox_components_summary.csv
Summarizes the relative contribution of habitat radiomics, clinical variables, and postoperative ctDNA in the final fused Cox model.

This file defines how the individual modality-specific linear predictors are combined into a single risk score.

3.3 Baseline survival function

baseline_survival_1y2y3y.csv
Baseline survival probabilities at 1, 2, and 3 years, estimated from the full-data Cox model using an offset-based refitting strategy.

These values allow conversion of linear predictors into absolute recurrence risk.

4. Inference Principle

Given a patient-specific linear predictor (LP), absolute risk is calculated as:
S(t∣x)=S0​(t)exp(LP),Risk(t)=1−S(t∣x)
where:
S0 (t) is provided in baseline_survival_1y2y3y.csv
LP is computed using the fixed Cox coefficients supplied in assets/

5. Expected Inputs for New Data

To apply the model to an external cohort, users must independently derive:

Habitat cluster scores corresponding to the clusters listed in
Top3_clusters_terms_perH.txt

Clinical variable(s) used in the original model

Postoperative ctDNA status (as defined in the manuscript)

No outcome or follow-up data are required for inference.

6. Reproducibility and Limitations

This repository supports inference only, not retraining or feature selection

Preprocessing steps (e.g., habitat construction, feature extraction) are described in detail in the manuscript

The provided assets represent the final locked model, as used for reporting results

7. Citation

If you use these assets for external validation or methodological comparison, please cite the associated manuscript:

Habitat radiomics–driven risk stratification integrating clinical features and postoperative ctDNA for recurrence prediction in resected non–small cell lung cancer.

(Full citation to be added upon publication.)

8. Contact

For questions regarding model usage or interpretation, please contact the corresponding author listed in the manuscript.
