"""Patient-level molecular metrics; patients, not variant rows, are the unit of analysis."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import proportion_confint

from akstats.config import CLONALITY_THRESHOLD

STAGES = {"Normal": "Normal_MAF", "AK": "AK_MAF", "cSCC": "SCC_MAF"}


def patient_level_maf(axis: pd.DataFrame, all_cases: pd.Series) -> pd.DataFrame:
    """Summarize the maximum observed variant MAF per patient, group and stage.

    Zero means no qualifying variant was observed in the filtered axis for that
    patient/group/stage; it is not a measured wild-type MAF.
    """
    cases = sorted(all_cases.dropna().astype(str).unique())
    rows: list[dict] = []
    for case in cases:
        patient = axis.loc[axis["Case"].astype(str).eq(case)]
        for group in ("ARID2", "MAPK"):
            subset = patient.loc[patient["Biological_group"].eq(group)]
            for stage, column in STAGES.items():
                stage_observed = patient[column].notna().any()
                values = subset[column].dropna()
                rows.append({
                    "Case": case,
                    "Biological_group": group,
                    "Stage": stage,
                    "max_variant_maf": (
                        float(values.max()) if not values.empty else 0.0
                    ) if stage_observed else np.nan,
                    "variant_count": int(values.size),
                    "stage_observed": bool(stage_observed),
                    "present_at_threshold": (
                        bool(values.ge(CLONALITY_THRESHOLD).any())
                        if stage_observed else pd.NA
                    ),
                })
    return pd.DataFrame(rows)


def patient_level_summary(patient_maf: pd.DataFrame) -> pd.DataFrame:
    """Aggregate patient-level MAF and prevalence with Wilson 95% confidence intervals."""
    rows: list[dict] = []
    for (group, stage), frame in patient_maf.groupby(
        ["Biological_group", "Stage"], sort=False
    ):
        observed = frame.dropna(subset=["max_variant_maf"]).drop_duplicates("Case")
        n = int(observed["Case"].nunique())
        positive = int(observed["present_at_threshold"].fillna(False).sum())
        low, high = proportion_confint(positive, n, method="wilson") if n else (np.nan, np.nan)
        values = observed["max_variant_maf"]
        rows.append({
            "Biological_group": group,
            "Stage": stage,
            "n_patients": n,
            "median_patient_max_maf": float(values.median()) if n else np.nan,
            "q1_patient_max_maf": float(values.quantile(.25)) if n else np.nan,
            "q3_patient_max_maf": float(values.quantile(.75)) if n else np.nan,
            "patients_positive": positive,
            "prevalence": positive / n if n else np.nan,
            "prevalence_ci_low": float(low),
            "prevalence_ci_high": float(high),
        })
    return pd.DataFrame(rows)


def patient_level_tests(patient_maf: pd.DataFrame) -> pd.DataFrame:
    """Run paired tests on observed patient-stage pairs and adjust each test family.

    Missing tissue-stage observations are excluded pairwise/complete-case; they are
    never imputed as zero. Benjamini-Hochberg q-values are calculated across ARID2
    and MAPK within each test family (Friedman, Wilcoxon, exact McNemar).
    """
    rows: list[dict] = []
    for group in ("ARID2", "MAPK"):
        frame = patient_maf.loc[patient_maf["Biological_group"].eq(group)]
        wide = frame.pivot(index="Case", columns="Stage", values="max_variant_maf")
        wide = wide.reindex(columns=["Normal", "AK", "cSCC"])
        complete = wide.dropna(subset=["Normal", "AK", "cSCC"])
        if len(complete) < 2:
            friedman_stat = friedman_p = np.nan
        else:
            try:
                friedman = stats.friedmanchisquare(
                    complete["Normal"], complete["AK"], complete["cSCC"]
                )
                friedman_stat, friedman_p = float(friedman.statistic), float(friedman.pvalue)
            except ValueError:
                friedman_stat = friedman_p = np.nan

        paired = wide[["AK", "cSCC"]].dropna()
        if len(paired) < 2:
            wilcoxon_stat = wilcoxon_p = np.nan
        else:
            try:
                result = stats.wilcoxon(
                    paired["AK"], paired["cSCC"], zero_method="wilcox"
                )
                wilcoxon_stat, wilcoxon_p = float(result.statistic), float(result.pvalue)
            except ValueError:
                wilcoxon_stat = wilcoxon_p = np.nan

        presence = frame.pivot(index="Case", columns="Stage", values="present_at_threshold")
        presence = presence.reindex(columns=["AK", "cSCC"]).dropna()
        gained = int((~presence["AK"].astype(bool) & presence["cSCC"].astype(bool)).sum())
        lost = int((presence["AK"].astype(bool) & ~presence["cSCC"].astype(bool)).sum())
        discordant = gained + lost
        mcnemar_p = (
            np.nan if presence.empty else
            float(stats.binomtest(min(gained, lost), discordant, .5).pvalue)
            if discordant else 1.0
        )
        rows.append({
            "Biological_group": group,
            "n_patients": len(complete),
            "n_ak_cscc_pairs": len(paired),
            "n_mcnemar_pairs": len(presence),
            "friedman_statistic": friedman_stat,
            "friedman_p": friedman_p,
            "friedman_q_bh": np.nan,
            "wilcoxon_statistic": wilcoxon_stat,
            "wilcoxon_p": wilcoxon_p,
            "wilcoxon_q_bh": np.nan,
            "presence_gained_AK_to_cSCC": gained,
            "presence_lost_AK_to_cSCC": lost,
            "mcnemar_exact_p": mcnemar_p,
            "mcnemar_q_bh": np.nan,
        })

    result = pd.DataFrame(rows)
    for p_column, q_column in (
        ("friedman_p", "friedman_q_bh"),
        ("wilcoxon_p", "wilcoxon_q_bh"),
        ("mcnemar_exact_p", "mcnemar_q_bh"),
    ):
        valid = result[p_column].notna()
        if valid.any():
            result.loc[valid, q_column] = multipletests(
                result.loc[valid, p_column].astype(float), method="fdr_bh"
            )[1]
    return result
