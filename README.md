# Retrospective Clinical Cohort & Real-World Evidence (RWE) Study: ART Retention & Refill Continuity

## 1. Research Objective
Evaluate patient treatment continuation, multi-month dispensing (MMD) refill adherence, and viral load monitoring outcomes—and identify demographic and refill-cadence factors associated with treatment interruption—across a multi-facility clinical cohort (`data.xlsx`, covering 288,183 records across 139 healthcare facilities).

## 2. Cohort Definition & Inclusion / Exclusion Criteria
* **Source Data:** Patient-level EMR / longitudinal clinical extract (`data.xlsx`, 96 clinical, demographic, laboratory, and care-status fields).
* **Inclusion Criteria:**
  * Non-null `Patient ID`
  * Valid `ART Start Date (yyyy-mm-dd)` and `Last Pickup Date (yyyy-mm-dd)` with `Last Pickup Date >= ART Start Date`
  * Documented `Current ART Status`
  * `Client Verification Outcome` equal to `valid` or blank/unverified
* **Exclusion Criteria:**
  * Records flagged as `Invalid - Duplicates` or `Invalid - Biometrical Naive`
  * Records with `Client Verification Outcome = invalid`
  * Missing or chronologically invalid treatment start/pickup dates
* **Final Analytic Cohort:** **N = 234,689** eligible patient records.

## 3. Reference Date & Outcome Definitions
* **Reference / Cutoff Date (`as_of_date`):** Configurable evaluation date (default: `2026-10-31`).
* **Expected Next Pickup Date:** `Last Pickup Date` + `round(Months of ARV Refill * 30.4375 days)` (missing refill months imputed at `3.0` months and bounded between `0.5` and `12.0` months).
* **Primary Binary Outcome (`interrupted_28d`):** Treatment interruption defined as **>28 days overdue** past expected next pickup (`as_of_date - expected_next_pickup > 28`) **or** documented `IIT` / `Stopped Treatment` status, **excluding** terminal/transfer outcomes (`Died` and `Transferred Out`).
* **Secondary Clinical Endpoints:** Viral load suppression (`Cleaned Current Viral Load (c/ml) < 1,000 copies/mL`) and longitudinal time-to-disengagement (`IIT`, `Stopped Treatment`, or `Died`).

## 4. Key Analytical Findings (`N = 234,689`)
* **Treatment Interruption Rate:** **60,647 patients (25.8%)** experienced treatment interruption as of `2026-10-31` after excluding `Died` (n = 16,309) and `Transferred Out` (n = 20,277).
* **Bivariate Associations:** Age group ($\chi^2 = 15.19, p = 0.0043$), refill cadence ($\chi^2 = 10.33, p = 0.0013$), regimen line ($\chi^2 = 8.07, p = 0.0446$), and mean age (40.5 vs. 42.7 years, Welch $t = -2.12, p = 0.0349$) differed significantly by interruption status.
* **Longitudinal Survival & Multivariable Modeling:** Kaplan-Meier retention curves diverged sharply between `3+ Months (MMD)` and `<3 Months` refill cohorts (log-rank $p < 0.0001$), and multivariable logistic regression confirmed significantly elevated odds of interruption among `<3 Months` refill patients after adjusting for age and sex.

## 5. Repository Structure
```text
├── rwe_cohort_analysis.py       # End-to-end Python cohort, hypothesis testing, survival & logistic regression script
├── rwe_statistical_validation.R    # Parallel R statistical validation & Kaplan-Meier script
├── analytic_cohort.csv             # Cleaned, eligibility-filtered study dataset (N = 234,689)
├── kaplan_meier_refill_cadence.png # Kaplan-Meier retention curve comparing refill cadence cohorts
└── README.md                       # Clinical study protocol, methodology & findings
