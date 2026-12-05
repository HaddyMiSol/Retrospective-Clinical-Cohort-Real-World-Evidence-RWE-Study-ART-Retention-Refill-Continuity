import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt

try:
    from lifelines import KaplanMeierFitter
    from lifelines.statistics import logrank_test
    HAS_LIFELINES = True
except ImportError:
    HAS_LIFELINES = False


def run_rwe_cohort_analysis(
    file_path: str = "C:/Users/DELL/Documents/DataFi/data/input_path/data.xlsx",
    sheet_name: str = "Sheet1",
    as_of_date_str: str = "2026-10-31",
):
    # 1. Load dataset
    df = pd.read_excel(file_path, sheet_name=sheet_name)
    print(f"Raw records loaded: {len(df):,} | Unique Patient IDs: {df['Patient ID'].nunique():,}")

    # 2. Standardize dates, clinical status, and client verification outcome
    df["art_start"] = pd.to_datetime(df["ART Start Date (yyyy-mm-dd)"], errors="coerce")
    df["last_pickup"] = pd.to_datetime(df["Last Pickup Date (yyyy-mm-dd)"], errors="coerce")
    df["vl_cleaned"] = pd.to_numeric(df["Cleaned Current Viral Load (c/ml)"], errors="coerce")

    status_clean = df["Current ART Status"].astype(str).str.strip().str.upper()
    df["status_clean"] = np.where(df["Current ART Status"].isna(), np.nan, status_clean)
    df["status_grouped"] = df["status_clean"].str.split(";").str[0].str.strip()

    cvo_str = df["Client Verification Outcome"].astype(str).str.strip().str.lower()
    cvo_valid_or_blank = (
        df["Client Verification Outcome"].isna()
        | (cvo_str == "")
        | (cvo_str == "nan")
        | (cvo_str == "valid")
    )

    # Inclusion / Exclusion criteria for retrospective cohort
    invalid_statuses = {"INVALID - DUPLICATES", "INVALID - BIOMETRICAL NAIVE","INVALID - NONEXISTENT"}
    eligible_mask = (
        df["Patient ID"].notna()
        & df["art_start"].notna()
        & df["last_pickup"].notna()
        & df["status_grouped"].notna()
        & (~df["status_grouped"].isin(invalid_statuses))
        & (df["last_pickup"] >= df["art_start"])
        & cvo_valid_or_blank
    )
    cohort = df.loc[eligible_mask].copy()
    print(f"Eligible analytic cohort (N): {len(cohort):,}")

    # Derive expected next pickup, days overdue as of reference date, and interruption flags
    as_of_date = pd.Timestamp(as_of_date_str)
    refill_months = cohort["Months of ARV Refill"].fillna(3.0).clip(lower=0.5, upper=6.0)
    cohort["refill_days"] = (refill_months * 30.4375).round(0)
    cohort["expected_next_pickup"] = cohort["last_pickup"] + pd.to_timedelta(cohort["refill_days"], unit="D")
    cohort["days_overdue"] = (as_of_date - cohort["expected_next_pickup"]).dt.days

    # Exclude Died and Transferred Out from overdue-refill and interruption flags
    terminal_statuses = {"DIED", "TRANSFERRED OUT"} #, "STOPPED TREATMENT"
    cohort["overdue_28d_flag"] = np.where(
        cohort["status_grouped"].isin(terminal_statuses),
        0,
        (cohort["days_overdue"] > 28).astype(int),
    )
    cohort["interrupted_28d"] = np.where(
        cohort["status_grouped"].isin(terminal_statuses),
        0,
        ((cohort["days_overdue"] > 28) | (cohort["status_grouped"].isin({"IIT", "STOPPED TREATMENT"}))).astype(int),
    )

    cohort["age_group"] = pd.cut(
        cohort["Age"],
        bins=[0, 14, 24, 34, 49, 120],
        labels=["0-14", "15-24", "25-34", "35-49", "50+"],
        right=True,
    )
    cohort["mmd_3plus"] = np.where(
        cohort["Months of ARV Refill"].fillna(0) >= 3.0,
        "3+ Months (MMD)",
        "<3 Months",
    )
    cohort["vl_suppressed"] = np.where(
        cohort["vl_cleaned"].notna(),
        (cohort["vl_cleaned"] < 1000).astype(int),
        np.nan,
    )

    print(f"As-of date: {as_of_date.date()}")
    print(f"Overdue >28d (excluding Died/Transferred Out): {cohort['overdue_28d_flag'].sum():,}")
    print(
        f"Interrupted >28d or IIT/Stopped (excluding Died/Transferred Out): "
        f"{cohort['interrupted_28d'].sum():,} ({cohort['interrupted_28d'].mean() * 100:.1f}%)"
    )

    # Chi-square (categorical) & Independent t-test (continuous)
    print("\n--- Chi-Square Tests vs. Treatment Interruption ---")
    for col in ["Sex", "age_group", "mmd_3plus", "Current Regimen Line"]:
        sub = cohort[[col, "interrupted_28d"]].dropna()
        ct = pd.crosstab(sub[col], sub["interrupted_28d"])
        chi2, p_val, dof, _ = stats.chi2_contingency(ct)
        print(f"{col}: chi2 = {chi2:.2f}, dof = {dof}, p = {p_val:.4e}")

    age_int = cohort.loc[cohort["interrupted_28d"] == 1, "Age"].dropna()
    age_ret = cohort.loc[cohort["interrupted_28d"] == 0, "Age"].dropna()
    t_stat, t_pval = stats.ttest_ind(age_int, age_ret, equal_var=False)
    print(
        f"Age (Welch t-test): Interrupted mean={age_int.mean():.1f} vs "
        f"Retained mean={age_ret.mean():.1f}, t={t_stat:.2f}, p={t_pval:.4e}"
    )

    # Time-to-Event / Retention Analysis (Kaplan-Meier & Log-Rank Test)
    cohort["time_on_art_days"] = (cohort["last_pickup"] - cohort["art_start"]).dt.days.clip(lower=1)
    cohort["event_disengaged"] = cohort["status_grouped"].isin({"IIT", "STOPPED TREATMENT", "DIED"}).astype(int)

    km_df = cohort[cohort["mmd_3plus"].isin(["3+ Months (MMD)", "<3 Months"])].copy()
    plt.figure(figsize=(8, 5))

    if HAS_LIFELINES:
        kmf = KaplanMeierFitter()
        for grp, gdf in km_df.groupby("mmd_3plus"):
            kmf.fit(durations=gdf["time_on_art_days"], event_observed=gdf["event_disengaged"], label=grp)
            kmf.plot_survival_function(ci_show=True)
        mmd_yes = km_df[km_df["mmd_3plus"] == "3+ Months (MMD)"]
        mmd_no = km_df[km_df["mmd_3plus"] == "<3 Months"]
        lr = logrank_test(
            mmd_yes["time_on_art_days"],
            mmd_no["time_on_art_days"],
            event_observed_A=mmd_yes["event_disengaged"],
            event_observed_B=mmd_no["event_disengaged"],
        )
        p_surv = lr.p_value
    else:
        for grp, gdf in km_df.groupby("mmd_3plus"):
            sf = sm.SurvfuncRight(gdf["time_on_art_days"], gdf["event_disengaged"])
            plt.step(sf.surv_times, sf.surv_prob, where="post", label=grp)
        _, p_surv = sm.duration.survdiff(
            km_df["time_on_art_days"],
            km_df["event_disengaged"],
            km_df["mmd_3plus"],
        )

    print(f"\n--- Kaplan-Meier Log-Rank Test p-value: {p_surv:.4e} ---")
    plt.title(f"Kaplan-Meier Retention Curve by Refill Cadence (Log-rank p = {p_surv:.4e})")
    plt.xlabel("Days Since ART Start")
    plt.ylabel("Estimated Retention Probability")
    plt.xlim(0, 1825)
    plt.legend()
    plt.tight_layout()
    plt.savefig("kaplan_meier_refill_cadence.png", dpi=300)
    plt.close()

    # 7. Multivariable Logistic Regression
    model_df = cohort.loc[
        ~cohort["status_grouped"].isin(terminal_statuses),
        ["interrupted_28d", "Age", "Sex", "mmd_3plus"],
    ].dropna().copy()
    model_df["Age"] = pd.to_numeric(model_df["Age"], errors="coerce")
    model_df = model_df.dropna()

    logit_mod = smf.logit("interrupted_28d ~ Age + C(Sex) + C(mmd_3plus)", data=model_df).fit(disp=False)
    params = logit_mod.params
    conf = logit_mod.conf_int()
    or_table = pd.DataFrame({
        "Adjusted_OR": np.exp(params),
        "CI_95_Lower": np.exp(conf[0]),
        "CI_95_Upper": np.exp(conf[1]),
        "p_value": logit_mod.pvalues,
    })
    print("\n--- Multivariable Logistic Regression (Adjusted Odds Ratios) ---")
    print(or_table.round(4).to_string())

    # Export cleaned analytic dataset
    cohort.to_csv("analytic_cohort.csv", index=False)
    print("\nSaved analytic_cohort.csv and kaplan_meier_refill_cadence.png successfully.")


if __name__ == "__main__":
    run_rwe_cohort_analysis()