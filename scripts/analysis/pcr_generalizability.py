#!/usr/bin/env python3
# ============================================================
# HARMONY symptom predictability generalizability analysis
#
# Goal:
#   Test whether aggregated multi-cohort training improves external
#   generalizability compared with single-cohort training.
#
# Targets:
#   - HAMD
#   - SHAPS
#
# Outputs:
#   - predictability_hamd_generalizability.csv
#   - predictability_shaps_generalizability.csv
#
# For each target × IDP family × harmonization approach:
#   1) Aggregated leave-one-cohort-out:
#        Train on all cohorts except held-out cohort.
#        Externally test on held-out cohort.
#   2) Single-cohort fitting:
#        Train on one cohort.
#        Externally test on each other cohort.
#
# Metrics:
#   - internal_cv_r2_mean: repeated 5-fold CV R² within training data
#   - external_r2: R² in external held-out cohort
#   - generalization_gap_r2: internal_cv_r2_mean - external_r2
#
# Leakage control:
#   - case-only modeling
#   - scaler fit on training data only
#   - feature-level age + sex residualization before PCA
#   - PCA fit on residualized training features only
#   - target age + sex residualization fit on training data only and
#     applied to internal test folds or external test cohort
# ============================================================

import os
import warnings
from typing import Dict, List, Tuple, Optional

import numpy as np
import pandas as pd

from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler


# ============================================================
# Config: same input structure as previous script
# ============================================================
idp_files = [
    "amp_HCP2016FS",
    "amp_ICA200",
    "amp_ICA25",
    "bilat_full_corr_HCP2016FS",
    "bilat_partial_corr_HCP2016FS",
    "cortical_myelin_HCP-MMP",
    "cortical_thickness_DKT",
    "cortical_thickness_HCP-MMP",
    "cortical_volume_DKT",
    "cortical_volume_HCP-MMP",
    "fa_JHU81",
    "full_corr_HCP2016FS",
    "full_corr_ICA200",
    "full_corr_ICA25",
    "ivf_JHU81",
    "md_JHU81",
    "ndi_JHU81",
    "odi_JHU81",
    "partial_corr_HCP2016FS",
    "partial_corr_ICA200",
    "partial_corr_ICA25",
    "skeleton_fa_JHU81",
    "skeleton_ivf_JHU81",
    "skeleton_md_JHU81",
    "skeleton_ndi_JHU81",
    "skeleton_odi_JHU81",
    "subcortical_volume_FS",
    "volume_HCP2016FS",
]

approaches = ["Unharmonized", "CovBat-GAM", "ComBat-GAM"]

HARMONY_ROOT = "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony"

IDP_PATHS = {
    "Unharmonized": (
        f"{HARMONY_ROOT}/output/5_idp/unharmonized/cleaned"
    ),
    "CovBat-GAM": (
        f"{HARMONY_ROOT}/output/5_idp/harmonized/covbat_gam"
    ),
    "ComBat-GAM": (
        f"{HARMONY_ROOT}/output/5_idp/harmonized/combat_gam"
    ),
}

SHAPS_CSV = (
    f"{HARMONY_ROOT}/data/"
    "Freeze7_shaps_subset_1rowpp_wAnhedoniaScores.csv"
)

HAMD_CSV = (
    f"{HARMONY_ROOT}/data/"
    "Freeze7_hamd_subset_1rowpp.csv"
)

OUT_DIR = (
    f"{HARMONY_ROOT}/output/6_analysis/"
    "symptoms_predictability"
)

os.makedirs(OUT_DIR, exist_ok=True)


# ============================================================
# Analysis settings
# ============================================================
PCA_K = 25
N_SPLITS = 5
N_ITERATIONS = 100
BASE_RANDOM_STATE = 37

# Minimum samples for a usable external R².
# R² is poorly defined when external n < 2.
MIN_EXTERNAL_N = 3


# ============================================================
# Target-specific configuration
# ============================================================
TARGET_CONFIG = {
    "hamd": {
        "target_col": "hamd_hamd_total",
        "clinical_csv": HAMD_CSV,
        "out_csv": f"{OUT_DIR}/predictability_hamd_generalizability.csv",
    },
    "shaps": {
        "target_col": "shaps_anhedonia_sum",
        "clinical_csv": SHAPS_CSV,
        "out_csv": f"{OUT_DIR}/predictability_shaps_generalizability.csv",
    },
}


# ============================================================
# Clinical lookup
# ============================================================
def load_target_lookup(clinical_csv: str, target_col: str) -> pd.DataFrame:
    """
    Load phenotype, age, sex, and the target column.

    Sex is recoded:
      M -> 1
      F -> 2
    """
    clinical = pd.read_csv(clinical_csv)

    needed = [
        "mr_id",
        "ndar_subject01_phenotype",
        "interview_age",
        "sex",
    ]

    if target_col not in needed:
        needed.append(target_col)

    missing = [col for col in needed if col not in clinical.columns]
    if missing:
        raise ValueError(
            f"Missing required column(s) in {clinical_csv}: {missing}"
        )

    lut = clinical[needed].copy()

    sex_clean = (
        lut["sex"]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    lut["sex_numeric"] = sex_clean.map({
        "M": 1,
        "MALE": 1,
        "1": 1,
        "F": 2,
        "FEMALE": 2,
        "2": 2,
    })

    keep_cols = [
        "mr_id",
        "ndar_subject01_phenotype",
        "interview_age",
        "sex_numeric",
    ]

    if target_col not in keep_cols:
        keep_cols.append(target_col)

    lut = (
        lut[keep_cols]
        .drop_duplicates(subset="mr_id")
        .copy()
    )

    return lut


# ============================================================
# Load IDP files and merge target + phenotype + age + sex
# ============================================================
def load_frames_with_target(
    idp: str,
    target_lut: pd.DataFrame,
    target_col: str,
) -> Dict[str, pd.DataFrame]:
    """
    Merge target, phenotype, age, and clinically sourced sex into
    all three IDP versions using mr_id.

    Existing clinical columns are dropped so all approaches use the
    same clinical information from the lookup file.
    """
    cols_to_drop = list({
        target_col,
        "ndar_subject01_phenotype",
        "interview_age",
        "sex",
        "sex_numeric",
    })

    dfs = {}

    for approach in approaches:
        in_csv = f"{IDP_PATHS[approach]}/{idp}.csv"

        if not os.path.exists(in_csv):
            raise FileNotFoundError(f"Missing IDP file: {in_csv}")

        df = (
            pd.read_csv(in_csv)
            .drop(columns=cols_to_drop, errors="ignore")
            .merge(target_lut, on="mr_id", how="left")
        )

        if "study" not in df.columns:
            raise ValueError(
                f"Missing required 'study' column in IDP file: {in_csv}"
            )

        dfs[approach] = df

    return dfs


# ============================================================
# Shared IDP feature set
# ============================================================
def common_features(
    dfs: Dict[str, pd.DataFrame],
    target_col: str,
) -> List[str]:
    """
    Use only numeric IDP features shared across all three approaches.
    Remove metadata and all clinical variables.
    """
    drop_cols = {
        "src_subject_id",
        "subject_id",
        "mr_id",
        "study",
        "sex",
        "sex_numeric",
        "ndar_subject01_phenotype",
        "interview_age",
        "shaps_anhedonia_sum",
        "hamd_hamd_total",
        target_col,
    }

    feature_sets = [
        set(df.select_dtypes(include=[np.number]).columns) - drop_cols
        for df in dfs.values()
    ]

    return sorted(set.intersection(*feature_sets))


# ============================================================
# Complete-case filtering and case selection
# ============================================================
def complete_case_filter(
    df: pd.DataFrame,
    features: List[str],
    target_col: str,
) -> pd.DataFrame:
    """
    Keep rows with:
      - non-missing phenotype
      - non-missing study
      - non-missing age
      - non-missing sex_numeric
      - non-missing target
      - no missing values across any IDP feature
    """
    required_cols = list(dict.fromkeys(
        [
            "ndar_subject01_phenotype",
            "study",
            "interview_age",
            "sex_numeric",
            target_col,
        ]
        + features
    ))

    return (
        df
        .dropna(subset=required_cols)
        .copy()
    )


def keep_cases_only(df: pd.DataFrame) -> pd.DataFrame:
    """
    Keep cases only. Controls are not used anywhere in this analysis.
    """
    pheno = (
        df["ndar_subject01_phenotype"]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    return (
        df.loc[pheno.ne("CONTROL")]
        .copy()
    )


def normalize_study_labels(df: pd.DataFrame) -> pd.DataFrame:
    """
    Standardize study/cohort labels for grouping.
    """
    out = df.copy()
    out["study"] = (
        out["study"]
        .astype(str)
        .str.strip()
        .str.upper()
    )
    return out


# ============================================================
# Model fitting and prediction helpers
# ============================================================
def max_valid_pca_k(n_train: int, n_features: int) -> int:
    return int(min(PCA_K, n_train - 1, n_features))


def fit_pcr_pipeline(
    X_train_raw: np.ndarray,
    y_train_raw: np.ndarray,
    age_train: np.ndarray,
    sex_train: np.ndarray,
) -> Dict:
    """
    Fit leak-safe PCR pipeline on training data only.

    Steps:
      1) Scale features.
      2) Residualize scaled features for age + sex.
      3) Fit PCA on residualized features.
      4) Residualize target for age + sex.
      5) Fit linear regression on PCs to residualized target.
    """
    n_train, n_features = X_train_raw.shape
    k_pca = max_valid_pca_k(n_train=n_train, n_features=n_features)

    if k_pca < 1:
        raise ValueError("PCA has no valid component dimension.")

    cov_train = np.column_stack([age_train, sex_train])

    scaler = StandardScaler()
    X_train_scaled = scaler.fit_transform(X_train_raw)

    x_cov_model = LinearRegression()
    x_cov_model.fit(cov_train, X_train_scaled)

    X_train_resid = X_train_scaled - x_cov_model.predict(cov_train)

    pca = PCA(n_components=k_pca, random_state=0)
    X_train_pca = pca.fit_transform(X_train_resid)

    y_cov_model = LinearRegression()
    y_cov_model.fit(cov_train, y_train_raw)

    y_train_resid = y_train_raw - y_cov_model.predict(cov_train)

    pred_model = LinearRegression()
    pred_model.fit(X_train_pca, y_train_resid)

    return {
        "scaler": scaler,
        "x_cov_model": x_cov_model,
        "pca": pca,
        "y_cov_model": y_cov_model,
        "pred_model": pred_model,
        "k_pca": k_pca,
        "n_train": int(n_train),
        "n_features": int(n_features),
        "y_train_resid_variance": float(np.var(y_train_resid)),
    }


def predict_with_pcr_pipeline(
    pipeline: Dict,
    X_test_raw: np.ndarray,
    y_test_raw: np.ndarray,
    age_test: np.ndarray,
    sex_test: np.ndarray,
) -> Dict:
    """
    Apply training-fitted PCR pipeline to held-out data.

    Returns residualized target, predictions, and R².
    """
    cov_test = np.column_stack([age_test, sex_test])

    X_test_scaled = pipeline["scaler"].transform(X_test_raw)
    X_test_resid = X_test_scaled - pipeline["x_cov_model"].predict(cov_test)
    X_test_pca = pipeline["pca"].transform(X_test_resid)

    y_test_resid = y_test_raw - pipeline["y_cov_model"].predict(cov_test)
    y_pred = pipeline["pred_model"].predict(X_test_pca)

    score = r2_score(y_test_resid, y_pred)

    return {
        "r2": float(score),
        "y_test_resid": y_test_resid,
        "y_pred": y_pred,
        "target_residual_variance": float(np.var(y_test_resid)),
        "target_residual_max_abs": float(np.max(np.abs(y_test_resid))),
    }


def get_arrays(
    df: pd.DataFrame,
    features: List[str],
    target_col: str,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    X = df[features].astype(float).to_numpy()
    y = df[target_col].astype(float).to_numpy()
    age = df["interview_age"].astype(float).to_numpy()
    sex = df["sex_numeric"].astype(float).to_numpy()
    return X, y, age, sex


# ============================================================
# Internal CV within training data
# ============================================================
def internal_repeated_cv_r2(
    train_df: pd.DataFrame,
    features: List[str],
    target_col: str,
    base_seed_offset: int = 0,
) -> Dict:
    """
    Estimate internal performance using repeated 5-fold CV within the
    training data only.

    Every fold performs scaling, feature residualization, PCA, target
    residualization, and model fitting using training-fold data only.
    """
    n_obs = int(len(train_df))

    if n_obs < N_SPLITS + 2:
        raise ValueError(
            f"Too few training samples for {N_SPLITS}-fold CV: n={n_obs}"
        )

    X_all, y_all, age_all, sex_all = get_arrays(
        df=train_df,
        features=features,
        target_col=target_col,
    )

    fold_rows = []
    k_values = []

    for iteration in range(1, N_ITERATIONS + 1):
        seed = BASE_RANDOM_STATE + base_seed_offset + iteration - 1

        cv = KFold(
            n_splits=N_SPLITS,
            shuffle=True,
            random_state=seed,
        )

        for fold_number, (tr_idx, te_idx) in enumerate(
            cv.split(np.arange(n_obs)),
            start=1,
        ):
            pipeline = fit_pcr_pipeline(
                X_train_raw=X_all[tr_idx, :],
                y_train_raw=y_all[tr_idx],
                age_train=age_all[tr_idx],
                sex_train=sex_all[tr_idx],
            )

            pred = predict_with_pcr_pipeline(
                pipeline=pipeline,
                X_test_raw=X_all[te_idx, :],
                y_test_raw=y_all[te_idx],
                age_test=age_all[te_idx],
                sex_test=sex_all[te_idx],
            )

            fold_rows.append({
                "iteration": iteration,
                "random_state": seed,
                "fold": fold_number,
                "fold_r2": pred["r2"],
                "fold_target_residual_variance": pred[
                    "target_residual_variance"
                ],
            })

            k_values.append(pipeline["k_pca"])

    fold_df = pd.DataFrame(fold_rows)

    iter_df = (
        fold_df
        .groupby(["iteration", "random_state"], as_index=False)
        .agg(
            iteration_r2=("fold_r2", "mean"),
            iteration_r2_fold_sd=(
                "fold_r2",
                lambda s: float(np.std(s, ddof=1)),
            ),
        )
    )

    return {
        "internal_cv_r2_mean": float(fold_df["fold_r2"].mean()),
        "internal_cv_r2_sd_fold": float(fold_df["fold_r2"].std(ddof=1)),
        "internal_cv_r2_mean_iteration": float(
            iter_df["iteration_r2"].mean()
        ),
        "internal_cv_r2_sd_iteration": float(
            iter_df["iteration_r2"].std(ddof=1)
        ),
        "internal_cv_n_folds_total": int(len(fold_df)),
        "internal_cv_n_iterations": int(N_ITERATIONS),
        "internal_cv_n_splits": int(N_SPLITS),
        "internal_cv_k_pca_min": int(np.min(k_values)),
        "internal_cv_k_pca_max": int(np.max(k_values)),
        "internal_cv_target_residual_variance_mean": float(
            fold_df["fold_target_residual_variance"].mean()
        ),
    }


# ============================================================
# External evaluation
# ============================================================
def external_train_test_r2(
    train_df: pd.DataFrame,
    test_df: pd.DataFrame,
    features: List[str],
    target_col: str,
) -> Dict:
    """
    Fit PCR on full training data and externally evaluate on test cohort.
    """
    if len(train_df) < PCA_K + 2:
        # This is not a hard technical requirement because k is reduced,
        # but it is a useful warning for interpretation.
        warnings.warn(
            f"Small training sample for PCA_K={PCA_K}: n_train={len(train_df)}. "
            "PCA dimension will be reduced automatically.",
            RuntimeWarning,
        )

    if len(train_df) < N_SPLITS + 2:
        raise ValueError(
            f"Too few training samples for model fitting: n={len(train_df)}"
        )

    if len(test_df) < MIN_EXTERNAL_N:
        raise ValueError(
            f"Too few external test samples for R²: n={len(test_df)}"
        )

    X_train, y_train, age_train, sex_train = get_arrays(
        df=train_df,
        features=features,
        target_col=target_col,
    )

    X_test, y_test, age_test, sex_test = get_arrays(
        df=test_df,
        features=features,
        target_col=target_col,
    )

    pipeline = fit_pcr_pipeline(
        X_train_raw=X_train,
        y_train_raw=y_train,
        age_train=age_train,
        sex_train=sex_train,
    )

    pred = predict_with_pcr_pipeline(
        pipeline=pipeline,
        X_test_raw=X_test,
        y_test_raw=y_test,
        age_test=age_test,
        sex_test=sex_test,
    )

    return {
        "external_r2": pred["r2"],
        "external_target_residual_variance": pred[
            "target_residual_variance"
        ],
        "external_target_residual_max_abs": pred[
            "target_residual_max_abs"
        ],
        "external_fit_k_pca": int(pipeline["k_pca"]),
        "external_fit_y_train_resid_variance": float(
            pipeline["y_train_resid_variance"]
        ),
    }


# ============================================================
# Train/test scenario builders
# ============================================================
def cohort_order_from_data(df: pd.DataFrame) -> List[str]:
    """
    Return sorted cohort labels.
    If you want fixed display order, edit this function.
    """
    return sorted(df["study"].dropna().astype(str).unique().tolist())


def make_generalizability_scenarios(df_case: pd.DataFrame) -> List[Dict]:
    """
    Build aggregated leave-one-cohort-out and single-cohort external
    generalization scenarios.
    """
    cohorts = cohort_order_from_data(df_case)
    scenarios = []

    # --------------------------------------------------------
    # Aggregated leave-one-cohort-out:
    # train on all other cohorts, test on held-out cohort.
    # --------------------------------------------------------
    for test_cohort in cohorts:
        train_cohorts = [c for c in cohorts if c != test_cohort]

        scenarios.append({
            "training_strategy": "aggregated_leave_one_cohort_out",
            "train_cohort": " + ".join(train_cohorts),
            "train_cohorts": train_cohorts,
            "n_train_cohorts": len(train_cohorts),
            "test_cohort": test_cohort,
        })

    # --------------------------------------------------------
    # Single-cohort fitting:
    # train on one cohort, test on every other cohort.
    # --------------------------------------------------------
    for train_cohort in cohorts:
        for test_cohort in cohorts:
            if train_cohort == test_cohort:
                continue

            scenarios.append({
                "training_strategy": "single_cohort",
                "train_cohort": train_cohort,
                "train_cohorts": [train_cohort],
                "n_train_cohorts": 1,
                "test_cohort": test_cohort,
            })

    return scenarios


# ============================================================
# Run one target
# ============================================================
def run_target_generalizability(
    target_name: str,
    target_col: str,
    clinical_csv: str,
    out_csv: str,
):
    print("\n" + "=" * 120)
    print(f"Running PCR generalizability analysis: {target_name}")
    print(f"Outcome: {target_col}")
    print(
        "Workflow: case-only modeling; feature-level age + sex residualization "
        "before PCA; HAMD/SHAPS target residualization by age + sex; "
        "internal repeated CV within training data; external held-out cohort R²."
    )
    print("=" * 120)

    target_lut = load_target_lookup(
        clinical_csv=clinical_csv,
        target_col=target_col,
    )

    results = []

    for idp in idp_files:
        print(f"\n{idp}")

        try:
            dfs = load_frames_with_target(
                idp=idp,
                target_lut=target_lut,
                target_col=target_col,
            )
        except (FileNotFoundError, ValueError) as e:
            print(f"  [WARN] {e}")
            continue

        features = common_features(
            dfs=dfs,
            target_col=target_col,
        )

        if not features:
            print("  [WARN] No common numeric IDP features. Skipping.")
            continue

        # ----------------------------------------------------
        # Complete-case filtering, cases only, normalize cohort labels
        # ----------------------------------------------------
        dfs_case_complete = {
            approach: normalize_study_labels(
                keep_cases_only(
                    complete_case_filter(
                        df=df,
                        features=features,
                        target_col=target_col,
                    )
                )
            )
            for approach, df in dfs.items()
        }

        # ----------------------------------------------------
        # Match exact same complete-case cases across approaches
        # ----------------------------------------------------
        common_case_mrids = set.intersection(*[
            set(df["mr_id"])
            for df in dfs_case_complete.values()
        ])

        if not common_case_mrids:
            print("  [WARN] No common complete-case case mr_id values. Skipping.")
            continue

        for approach in approaches:
            print(f"  {approach}")

            df_case = (
                dfs_case_complete[approach]
                .loc[
                    dfs_case_complete[approach]["mr_id"].isin(
                        common_case_mrids
                    )
                ]
                .sort_values("mr_id")
                .reset_index(drop=True)
            )

            cohorts = cohort_order_from_data(df_case)
            cohort_counts = (
                df_case["study"].value_counts().sort_index().to_dict()
            )

            print(f"    Cohorts: {cohorts}")
            print(f"    Case counts by cohort: {cohort_counts}")

            if len(cohorts) < 2:
                print(
                    "    [WARN] Need at least 2 cohorts for generalizability. "
                    "Skipping."
                )
                continue

            scenarios = make_generalizability_scenarios(df_case)

            for scenario_idx, scenario in enumerate(scenarios, start=1):
                train_cohorts = scenario["train_cohorts"]
                test_cohort = scenario["test_cohort"]

                train_df = (
                    df_case.loc[df_case["study"].isin(train_cohorts)]
                    .copy()
                    .reset_index(drop=True)
                )

                test_df = (
                    df_case.loc[df_case["study"].eq(test_cohort)]
                    .copy()
                    .reset_index(drop=True)
                )

                n_train = int(len(train_df))
                n_test = int(len(test_df))

                print(
                    "    "
                    f"[{scenario_idx:02d}/{len(scenarios):02d}] "
                    f"{scenario['training_strategy']} | "
                    f"train={scenario['train_cohort']} (n={n_train}) -> "
                    f"test={test_cohort} (n={n_test})"
                )

                if n_train < N_SPLITS + 2:
                    print("      [WARN] Too few training cases. Skipping.")
                    continue

                if n_test < MIN_EXTERNAL_N:
                    print("      [WARN] Too few external test cases. Skipping.")
                    continue

                try:
                    internal = internal_repeated_cv_r2(
                        train_df=train_df,
                        features=features,
                        target_col=target_col,
                        base_seed_offset=10_000 * scenario_idx,
                    )

                    external = external_train_test_r2(
                        train_df=train_df,
                        test_df=test_df,
                        features=features,
                        target_col=target_col,
                    )

                except Exception as e:
                    print(f"      [WARN] Scenario failed: {e}")
                    continue

                internal_r2 = internal["internal_cv_r2_mean"]
                external_r2 = external["external_r2"]
                gap = internal_r2 - external_r2

                result_row = {
                    "target": target_name,
                    "target_col": target_col,
                    "idp_file": idp,
                    "Approach": approach,

                    # Scenario labels
                    "training_strategy": scenario["training_strategy"],
                    "train_cohort": scenario["train_cohort"],
                    "train_cohorts_joined": scenario["train_cohort"],
                    "n_train_cohorts": int(scenario["n_train_cohorts"]),
                    "test_cohort": test_cohort,
                    "scenario_index": int(scenario_idx),

                    # Sample metadata
                    "n_train": int(n_train),
                    "n_test_external": int(n_test),
                    "n_total_available_cases": int(len(df_case)),
                    "n_features": int(len(features)),

                    # Workflow metadata
                    "pca_k_requested": int(PCA_K),
                    "pca_fit_sample": "Training cohort(s) only",
                    "prediction_sample": "External held-out cohort",
                    "case_only": True,
                    "foldwise_internal_cv": True,
                    "x_residualization_before_pca": True,
                    "target_residualization_applied": True,
                    "age_control": True,
                    "sex_control": True,
                    "sex_coding": "M=1, F=2",
                    "covariates_residualized_from": (
                        "Age + sex from feature matrix before PCA and from target"
                    ),

                    # Core results
                    "internal_cv_r2_mean": float(internal_r2),
                    "internal_cv_r2_sd_fold": internal[
                        "internal_cv_r2_sd_fold"
                    ],
                    "internal_cv_r2_mean_iteration": internal[
                        "internal_cv_r2_mean_iteration"
                    ],
                    "internal_cv_r2_sd_iteration": internal[
                        "internal_cv_r2_sd_iteration"
                    ],
                    "external_r2": float(external_r2),
                    "generalization_gap_r2": float(gap),

                    # Internal CV metadata
                    "internal_cv_n_folds_total": internal[
                        "internal_cv_n_folds_total"
                    ],
                    "internal_cv_n_iterations": internal[
                        "internal_cv_n_iterations"
                    ],
                    "internal_cv_n_splits": internal[
                        "internal_cv_n_splits"
                    ],
                    "internal_cv_k_pca_min": internal[
                        "internal_cv_k_pca_min"
                    ],
                    "internal_cv_k_pca_max": internal[
                        "internal_cv_k_pca_max"
                    ],
                    "internal_cv_target_residual_variance_mean": internal[
                        "internal_cv_target_residual_variance_mean"
                    ],

                    # External fit metadata
                    "external_fit_k_pca": external["external_fit_k_pca"],
                    "external_fit_y_train_resid_variance": external[
                        "external_fit_y_train_resid_variance"
                    ],
                    "external_target_residual_variance": external[
                        "external_target_residual_variance"
                    ],
                    "external_target_residual_max_abs": external[
                        "external_target_residual_max_abs"
                    ],
                }

                results.append(result_row)

                print(
                    "      "
                    f"internal_cv_r2={internal_r2:.4f}, "
                    f"external_r2={external_r2:.4f}, "
                    f"gap={gap:.4f}"
                )

                # --------------------------------------------
                # Checkpoint save after every scenario
                # --------------------------------------------
                res_partial = pd.DataFrame(results)

                if not res_partial.empty:
                    res_partial["Approach"] = pd.Categorical(
                        res_partial["Approach"],
                        categories=approaches,
                        ordered=True,
                    )

                    res_partial = (
                        res_partial
                        .sort_values([
                            "idp_file",
                            "Approach",
                            "training_strategy",
                            "test_cohort",
                            "train_cohort",
                        ])
                        .reset_index(drop=True)
                    )

                    res_partial.to_csv(out_csv, index=False)

            print(
                f"    [CHECKPOINT SAVED] {out_csv} "
                f"| rows so far: {len(results)}"
            )

    # ========================================================
    # Final save
    # ========================================================
    res = pd.DataFrame(results)

    if res.empty:
        print(
            f"\n[WARN] No results generated for {target_name}. "
            f"CSV was not saved."
        )
        return None

    res["Approach"] = pd.Categorical(
        res["Approach"],
        categories=approaches,
        ordered=True,
    )

    res = (
        res
        .sort_values([
            "idp_file",
            "Approach",
            "training_strategy",
            "test_cohort",
            "train_cohort",
        ])
        .reset_index(drop=True)
    )

    res.to_csv(out_csv, index=False)

    print(f"\nSaved: {out_csv}")
    print(f"Shape: {res.shape}")

    # Compact summary for console
    summary = (
        res
        .groupby([
            "target",
            "Approach",
            "training_strategy",
        ], observed=True)
        .agg(
            n_rows=("external_r2", "size"),
            mean_internal_cv_r2=("internal_cv_r2_mean", "mean"),
            mean_external_r2=("external_r2", "mean"),
            mean_generalization_gap_r2=("generalization_gap_r2", "mean"),
            median_external_r2=("external_r2", "median"),
            frac_external_r2_gt0=(
                "external_r2",
                lambda s: float(np.mean(np.asarray(s) > 0)),
            ),
        )
        .reset_index()
    )

    print("\nSummary:")
    print(summary.to_string(index=False))

    return res


# ============================================================
# Run HAMD and SHAPS generalizability analyses
# ============================================================
all_target_results_generalizability = {}

for target_name, cfg in TARGET_CONFIG.items():
    all_target_results_generalizability[target_name] = (
        run_target_generalizability(
            target_name=target_name,
            target_col=cfg["target_col"],
            clinical_csv=cfg["clinical_csv"],
            out_csv=cfg["out_csv"],
        )
    )

print("\nDone.")

