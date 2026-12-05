# Retrospective Clinical Cohort & Real-World Evidence (RWE) Study: ART Retention & Refill Continuity

## 1. Research Objective
Evaluate patient treatment continuation, multi-month dispensing (MMD) / refill adherence, and viral load monitoring outcomes—and identify demographic and refill-cadence factors associated with treatment interruption—across a multi-facility clinical cohort (`test_data.xlsx`, covering 1,999 records across 11 healthcare facilities in Jigawa State).

## 2. Cohort Definition & Inclusion / Exclusion Criteria
* **Source Data:** Patient-level EMR / longitudinal clinical extract (`test_data.xlsx`, 96 clinical, demographic, laboratory, and care-status fields).
* **Inclusion Criteria:**
  * Non-null `Patient ID`
  * Valid `ART Start Date (yyyy-mm-dd)` and `Last Pickup Date (yyyy-mm-dd)` with `Last Pickup Date >= ART Start Date`
  * Documented `Current ART Status`
* **Exclusion Criteria:**
  * Records flagged as `Invalid - Duplicates` or `Invalid - Biometrical Naive`
  * Missing or chronologically invalid treatment start/pickup dates

## 3. Follow-Up Period & Outcome Definitions
* **Observation / Follow-Up Window:** Longitudinal follow-up from `ART Start Date` through `Last Pickup Date` (latest observed pickup date in dataset: `2026-10-28`).
* **Primary Binary Outcome (`interrupted_28d`):** Treatment interruption defined as **>28 days overdue** past the expected next pickup date (computed from `Last Pickup Date` + `Months of ARV Refill × 30.4375 days`, defaulting to 3 months where unspecified) **or** documented `IIT` / `Stopped Treatment` status.
* **Secondary Clinical Metrics:** Viral load suppression (`Cleaned Current Viral Load (c/ml) < 1,000 copies/mL`) and time-to-disengagement (`IIT`, `Stopped Treatment`, or `Died`).

## 4. Statistical Methods & Tooling
* **Python (`pandas`, `numpy`, `scipy.stats`, `statsmodels`, `lifelines`, `matplotlib`):**
  * Cohort filtering, missing-value auditing, and status normalization (`STOPPED TREATMENT` variants, duplicate/biometric invalid exclusions)
  * Pearson's **Chi-square tests** (`chi2_contingency`) for categorical predictors (`Sex`, age group, refill cadence, regimen line) and **Welch's two-sample t-tests** (`ttest_ind`) for continuous age
  * **Kaplan-Meier survival curves** (`KaplanMeierFitter`) and **log-rank tests** (`logrank_test`) comparing retention across refill cadence groups
  * **Multivariable logistic regression** (`statsmodels.formula.api.logit`) estimating Adjusted Odds Ratios (aOR) and 95% confidence intervals
* **R (`readxl`, `dplyr`, `lubridate`, `survival`, `survminer`):**
  * Independent statistical cross-check replicating Chi-square tests, `t.test()`, `glm(..., family = binomial)`, and `Surv()` / `survfit()` / `survdiff()` Kaplan-Meier curves

## 5. Repository Structure
```text
├── rwe_cohort_analysis.py          # End-to-end Python cohort, hypothesis testing, survival & logistic regression script
├── rwe_statistical_validation.R    # Parallel R statistical validation & Kaplan-Meier script
├── test_data.xlsx                  # Sample EMR / clinical line-list dataset
└── README.md                       # Study documentation & methodology
