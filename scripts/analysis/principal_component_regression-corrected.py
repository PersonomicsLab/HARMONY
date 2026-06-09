#!/usr/bin/env python3
# ============================================================
# HARMONY symptom / age predictability
# Leak-safe, case-only age + sex controlled analyses
#
# Outputs unchanged:
#   - predictability_hamd_age-sex-control.csv
#   - predictability_shaps_age-sex-control.csv
#   - predictability_age_age-sex-control.csv
#
# Main leakage / interpretability fixes:
#   1) Case-only fitting: controls are not used for PCA or prediction.
#   2) Standardization is fit inside each CV training fold.
#   3) Age + sex residualization is applied at the FEATURE level before PCA.
#      The residualization model is fit on training cases only and applied to
#      held-out test cases.
#   4) PCA is fit after feature-level residualization, using training cases only.
#   5) HAMD/SHAPS targets are residualized for age + sex within each fold.
#   6) AGE target is NOT residualized from age + sex, because age ~ age + sex
#      makes the target nearly zero and R2 numerically unstable.
# ============================================================

import os
import warnings
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from joblib import Parallel, delayed
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler


# ============================================================
# Config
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

# Permutation settings
N_PERMUTATIONS = 100

# Parallelization used only for permutation null scores
N_JOBS = -1


# ============================================================
# Target-specific configuration
# ============================================================
TARGET_CONFIG = {
    "hamd": {
        "target_col": "hamd_hamd_total",
        "clinical_csv": HAMD_CSV,
        "out_csv": f"{OUT_DIR}/predictability_hamd_age-sex-control.csv",
        "target_residualization_label": (
            "Age + sex from feature matrix before PCA and from target"
        ),
        "residualize_target": True,
    },
    "shaps": {
        "target_col": "shaps_anhedonia_sum",
        "clinical_csv": SHAPS_CSV,
        "out_csv": f"{OUT_DIR}/predictability_shaps_age-sex-control.csv",
        "target_residualization_label": (
            "Age + sex from feature matrix before PCA and from target"
        ),
        "residualize_target": True,
    },
    "age": {
        "target_col": "interview_age",
        "clinical_csv": SHAPS_CSV,
        "out_csv": f"{OUT_DIR}/predictability_age_age-sex-control.csv",
        "target_residualization_label": (
            "Age + sex from feature matrix before PCA; age target not residualized"
        ),
        "residualize_target": False,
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
      - non-missing age
      - non-missing sex_numeric
      - non-missing target
      - no missing values across any IDP feature
    """
    required_cols = list(dict.fromkeys(
        [
            "ndar_subject01_phenotype",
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


# ============================================================
# Build matched repeated 5-fold CV splits
# ============================================================
def make_repeated_cv_splits(n_obs: int) -> List[Dict]:
    """
    Create 100 sets of shuffled 5-fold CV splits.
    The same splits are reused for:
      - observed repeated-CV R²
      - permutation p-value
    """
    split_sets = []

    for iteration in range(1, N_ITERATIONS + 1):
        seed = BASE_RANDOM_STATE + iteration - 1

        cv = KFold(
            n_splits=N_SPLITS,
            shuffle=True,
            random_state=seed,
        )

        folds = list(cv.split(np.arange(n_obs)))

        split_sets.append({
            "iteration": iteration,
            "random_state": seed,
            "folds": folds,
        })

    return split_sets


# ============================================================
# Fold-wise preprocessing to prevent leakage
# ============================================================
def fit_foldwise_x_preprocessing(
    X_all: np.ndarray,
    age_all: np.ndarray,
    sex_all: np.ndarray,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
) -> Dict:
    """
    Leak-safe feature preprocessing for one CV fold.

    Fit on training cases only:
      1) StandardScaler
      2) Age + sex residualization of scaled IDP features
      3) PCA on residualized training features

    Apply each fitted transform to that fold's held-out test cases.

    This replaces the previous workflow that residualized retained PC scores
    after PCA. Here, residualization is done before PCA, so PCA is estimated
    on age + sex residualized features.
    """
    X_train_raw = X_all[train_idx, :]
    X_test_raw = X_all[test_idx, :]

    age_train = age_all[train_idx]
    age_test = age_all[test_idx]

    sex_train = sex_all[train_idx]
    sex_test = sex_all[test_idx]

    cov_train = np.column_stack([age_train, sex_train])
    cov_test = np.column_stack([age_test, sex_test])

    k_pca = min(
        PCA_K,
        X_train_raw.shape[0] - 1,
        X_train_raw.shape[1],
    )

    if k_pca < 1:
        raise ValueError(
            "PCA has no valid component dimension in a training fold."
        )

    # --------------------------------------------------------
    # 1) Fold-wise scaling, fit on training cases only
    # --------------------------------------------------------
    scaler = StandardScaler()
    X_train_scaled = scaler.fit_transform(X_train_raw)
    X_test_scaled = scaler.transform(X_test_raw)

    # --------------------------------------------------------
    # 2) Feature-level covariate residualization BEFORE PCA
    #    Fit covariate model on training features only.
    #    Apply the same model to held-out test features.
    # --------------------------------------------------------
    x_cov_model = LinearRegression()
    x_cov_model.fit(cov_train, X_train_scaled)

    X_train_scaled_cov_resid = (
        X_train_scaled
        - x_cov_model.predict(cov_train)
    )
    X_test_scaled_cov_resid = (
        X_test_scaled
        - x_cov_model.predict(cov_test)
    )

    # --------------------------------------------------------
    # 3) PCA after feature-level residualization
    # --------------------------------------------------------
    pca = PCA(
        n_components=k_pca,
        random_state=0,
    )
    X_train_pca_cov_resid = pca.fit_transform(X_train_scaled_cov_resid)
    X_test_pca_cov_resid = pca.transform(X_test_scaled_cov_resid)

    return {
        "train_idx": train_idx,
        "test_idx": test_idx,
        "cov_train": cov_train,
        "cov_test": cov_test,
        "X_train_pca_cov_resid": X_train_pca_cov_resid,
        "X_test_pca_cov_resid": X_test_pca_cov_resid,
        "k_pca": int(k_pca),
    }


def residualize_y_train_test(
    y_train: np.ndarray,
    y_test: np.ndarray,
    cov_train: np.ndarray,
    cov_test: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Fit target residualization on training cases only, then apply
    it to the held-out test cases.
    """
    y_cov_model = LinearRegression()
    y_cov_model.fit(cov_train, y_train)

    y_train_cov_resid = (
        y_train
        - y_cov_model.predict(cov_train)
    )
    y_test_cov_resid = (
        y_test
        - y_cov_model.predict(cov_test)
    )

    return y_train_cov_resid, y_test_cov_resid


def get_fold_y_for_model(
    fold_data: Dict,
    residualize_target: bool,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Return the training and testing target used for prediction.

    For HAMD/SHAPS:
      residualize target by age + sex within fold.

    For AGE:
      skip target residualization. Residualizing age from age would leave
      nearly zero target variance and make R² numerically unstable.
    """
    if residualize_target:
        return residualize_y_train_test(
            y_train=fold_data["y_train_raw"],
            y_test=fold_data["y_test_raw"],
            cov_train=fold_data["cov_train"],
            cov_test=fold_data["cov_test"],
        )

    return fold_data["y_train_raw"], fold_data["y_test_raw"]


# ============================================================
# Prepare all fold-wise X transforms once per IDP × approach
# ============================================================
def build_fold_cache(
    X_all: np.ndarray,
    y_all: np.ndarray,
    age_all: np.ndarray,
    sex_all: np.ndarray,
    cv_split_sets: List[Dict],
) -> Tuple[List[Dict], List[int]]:
    """
    Build fold-specific X transforms once.

    These cached X transforms are used for:
      - observed repeated CV
      - permutation null scores

    This keeps scaling, feature-level residualization, and PCA leak-safe
    without refitting PCA for every permutation.
    """
    fold_cache = []
    k_pca_values = []

    for split_set in cv_split_sets:
        for fold_number, (train_idx, test_idx) in enumerate(
            split_set["folds"],
            start=1,
        ):
            fold_data = fit_foldwise_x_preprocessing(
                X_all=X_all,
                age_all=age_all,
                sex_all=sex_all,
                train_idx=train_idx,
                test_idx=test_idx,
            )

            fold_data.update({
                "iteration": split_set["iteration"],
                "random_state": split_set["random_state"],
                "fold": fold_number,
                "y_train_raw": y_all[train_idx],
                "y_test_raw": y_all[test_idx],
            })

            fold_cache.append(fold_data)
            k_pca_values.append(fold_data["k_pca"])

    return fold_cache, k_pca_values


# ============================================================
# Case-only prediction using fold-wise leak-safe preprocessing
# ============================================================
def repeated_case_prediction_leaksafe(
    fold_cache: List[Dict],
    n_case_prediction: int,
    residualize_target: bool,
) -> Tuple[List[Dict], List[float], np.ndarray]:
    """
    Run 100 × 5-fold case-only prediction.

    Within each fold:
      - X has already been scaled, residualized for age + sex, and PCA-reduced
        using training cases only.
      - HAMD/SHAPS target residualization is fit on training cases only.
      - AGE target residualization is skipped.
      - prediction model is fit on training cases only.
      - score is calculated on held-out test cases only.
    """
    fold_score_rows = []
    test_targets_used_for_scoring = []

    for fold_data in fold_cache:
        y_train_model, y_test_model = get_fold_y_for_model(
            fold_data=fold_data,
            residualize_target=residualize_target,
        )

        model = LinearRegression()
        model.fit(
            fold_data["X_train_pca_cov_resid"],
            y_train_model,
        )

        y_pred = model.predict(
            fold_data["X_test_pca_cov_resid"]
        )

        score = r2_score(
            y_test_model,
            y_pred,
        )

        fold_score_rows.append({
            "iteration": fold_data["iteration"],
            "random_state": fold_data["random_state"],
            "fold": fold_data["fold"],
            "fold_r2": float(score),
        })

        test_targets_used_for_scoring.append(y_test_model)

    fold_score_df = pd.DataFrame(fold_score_rows)

    iter_df = (
        fold_score_df
        .groupby(["iteration", "random_state"], as_index=False)
        .agg(
            r2=("fold_r2", "mean"),
            r2_fold_sd=("fold_r2", lambda s: float(np.std(s, ddof=1))),
        )
        .sort_values(["iteration", "random_state"])
        .reset_index(drop=True)
    )

    iter_df["n_case_prediction"] = int(n_case_prediction)
    iter_df["cv_folds"] = int(N_SPLITS)

    iter_rows = iter_df.to_dict(orient="records")
    all_fold_scores = fold_score_df["fold_r2"].astype(float).tolist()
    test_targets_used_for_scoring = np.concatenate(test_targets_used_for_scoring)

    return iter_rows, all_fold_scores, test_targets_used_for_scoring


# ============================================================
# Permutation p-value using same leak-safe fold-wise transforms
# ============================================================
def permutation_score_one_seed(
    seed: int,
    y_all: np.ndarray,
    fold_cache: List[Dict],
    residualize_target: bool,
) -> float:
    """
    Compute one permutation-null mean R².

    The target is permuted across cases once. For each fold:
      - use the same fold-wise X transforms
      - HAMD/SHAPS: fit target residualization on the permuted training target
      - AGE: skip target residualization, same as observed age analysis
      - fit prediction model on training target
      - score on held-out test target
    """
    rng = np.random.RandomState(seed)
    y_perm = rng.permutation(y_all)

    perm_fold_scores = []

    for fold_data in fold_cache:
        train_idx = fold_data["train_idx"]
        test_idx = fold_data["test_idx"]

        y_perm_train = y_perm[train_idx]
        y_perm_test = y_perm[test_idx]

        if residualize_target:
            y_perm_train_model, y_perm_test_model = residualize_y_train_test(
                y_train=y_perm_train,
                y_test=y_perm_test,
                cov_train=fold_data["cov_train"],
                cov_test=fold_data["cov_test"],
            )
        else:
            y_perm_train_model = y_perm_train
            y_perm_test_model = y_perm_test

        model = LinearRegression()
        model.fit(
            fold_data["X_train_pca_cov_resid"],
            y_perm_train_model,
        )

        y_perm_pred = model.predict(
            fold_data["X_test_pca_cov_resid"]
        )

        perm_score = r2_score(
            y_perm_test_model,
            y_perm_pred,
        )

        perm_fold_scores.append(float(perm_score))

    return float(np.mean(perm_fold_scores))


def permutation_pvalue_case_prediction_leaksafe(
    y_all: np.ndarray,
    fold_cache: List[Dict],
    observed_fold_scores: List[float],
    residualize_target: bool,
) -> Dict:
    """
    Permutation p-value for repeated-CV mean R².

    The observed statistic is the mean R² across all 100 × 5 folds,
    matching the previous overall repeated-CV score summary.
    """
    observed_score = float(np.mean(observed_fold_scores))

    perm_seeds = [
        BASE_RANDOM_STATE + 100_000 + i
        for i in range(N_PERMUTATIONS)
    ]

    permutation_scores = Parallel(n_jobs=N_JOBS)(
        delayed(permutation_score_one_seed)(
            seed=seed,
            y_all=y_all,
            fold_cache=fold_cache,
            residualize_target=residualize_target,
        )
        for seed in perm_seeds
    )

    permutation_scores = np.asarray(permutation_scores, dtype=float)

    p_value = float(
        (np.sum(permutation_scores >= observed_score) + 1)
        / (N_PERMUTATIONS + 1)
    )

    return {
        "perm_mean_r2": observed_score,
        "perm_pvalue": p_value,
        "n_permutations": int(N_PERMUTATIONS),
        "perm_r2_mean_null": float(np.mean(permutation_scores)),
        "perm_r2_sd_null": float(np.std(permutation_scores, ddof=1)),
    }


# ============================================================
# Run one target separately
# ============================================================
def run_target_prediction_age_sex_control(
    target_name: str,
    target_col: str,
    clinical_csv: str,
    out_csv: str,
    target_residualization_label: str,
    residualize_target: bool,
):
    print("\n" + "=" * 120)
    print(f"Running leak-safe age + sex controlled target: {target_name}")
    print(f"Outcome: {target_col}")
    print(
        "Workflow: case-only modeling; "
        "fold-wise scaler fit on training cases only; "
        "fold-wise age + sex residualization of IDP features before PCA; "
        "fold-wise PCA fit on residualized training features only; "
        "target residualization applied for HAMD/SHAPS but skipped for age; "
        "held-out test-case prediction."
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
        except FileNotFoundError as e:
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
        # Complete-case filtering, then cases only
        # ----------------------------------------------------
        dfs_case_complete = {
            approach: keep_cases_only(
                complete_case_filter(
                    df=df,
                    features=features,
                    target_col=target_col,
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

            n_case_prediction = int(len(df_case))

            if n_case_prediction < N_SPLITS + 2:
                print(
                    f"    [WARN] Too few cases for repeated 5-fold CV "
                    f"(n_case={n_case_prediction}). Skipping."
                )
                continue

            X_all = (
                df_case[features]
                .astype(float)
                .to_numpy()
            )

            y_all = (
                df_case[target_col]
                .astype(float)
                .to_numpy()
            )

            age_all = (
                df_case["interview_age"]
                .astype(float)
                .to_numpy()
            )

            sex_all = (
                df_case["sex_numeric"]
                .astype(float)
                .to_numpy()
            )

            cv_split_sets = make_repeated_cv_splits(
                n_obs=n_case_prediction
            )

            try:
                fold_cache, k_pca_values = build_fold_cache(
                    X_all=X_all,
                    y_all=y_all,
                    age_all=age_all,
                    sex_all=sex_all,
                    cv_split_sets=cv_split_sets,
                )
            except ValueError as e:
                print(f"    [WARN] {e}")
                continue

            iter_rows, observed_fold_scores, test_targets_used_for_scoring = (
                repeated_case_prediction_leaksafe(
                    fold_cache=fold_cache,
                    n_case_prediction=n_case_prediction,
                    residualize_target=residualize_target,
                )
            )

            perm_out = permutation_pvalue_case_prediction_leaksafe(
                y_all=y_all,
                fold_cache=fold_cache,
                observed_fold_scores=observed_fold_scores,
                residualize_target=residualize_target,
            )

            k_pca_min = int(np.min(k_pca_values))
            k_pca_max = int(np.max(k_pca_values))

            if k_pca_min == k_pca_max:
                k_pca_label = k_pca_min
            else:
                warnings.warn(
                    (
                        f"{idp} | {approach} | {target_name}: "
                        f"k_pca varied by fold ({k_pca_min}–{k_pca_max}). "
                        "The output 'k_pca' column records k_pca_min; "
                        "k_pca_max is also saved."
                    ),
                    RuntimeWarning,
                )
                k_pca_label = k_pca_min

            # ------------------------------------------------
            # Diagnostics for the target used for fold-wise scoring
            # ------------------------------------------------
            target_for_scoring_variance = float(
                np.var(test_targets_used_for_scoring)
            )
            target_for_scoring_max_abs = float(
                np.max(np.abs(test_targets_used_for_scoring))
            )

            if target_name == "age":
                print(
                    "    Age target diagnostics after skipping target residualization: "
                    f"variance={target_for_scoring_variance:.6e}, "
                    f"max|target|={target_for_scoring_max_abs:.6e}"
                )
            else:
                print(
                    "    Fold-wise residualized target diagnostics: "
                    f"variance={target_for_scoring_variance:.6e}, "
                    f"max|residual|={target_for_scoring_max_abs:.6e}"
                )

            for row in iter_rows:
                result_row = {
                    "target": target_name,
                    "target_col": target_col,
                    "idp_file": idp,
                    "Approach": approach,

                    # Workflow metadata
                    "pca_fit_sample": "Case training fold only",
                    "prediction_sample": "Held-out case test fold",
                    "foldwise_scaling": True,
                    "foldwise_pca": True,
                    "foldwise_covariate_residualization": True,
                    "x_residualization_before_pca": True,
                    "target_residualization_applied": bool(residualize_target),
                    "age_control": True,
                    "sex_control": True,
                    "sex_coding": "M=1, F=2",
                    "covariate_residualization_sample": (
                        "Training case fold; applied to held-out case fold"
                    ),
                    "covariates_residualized_from": (
                        target_residualization_label
                    ),

                    # PCA and sample metadata
                    "k_pca": k_pca_label,
                    "k_pca_min": k_pca_min,
                    "k_pca_max": k_pca_max,
                    "n_total_pca": n_case_prediction,
                    "n_control_pca": 0,
                    "n_case_pca": n_case_prediction,

                    # Fold-wise held-out target diagnostics.
                    # For HAMD/SHAPS: residualized target variance.
                    # For AGE: raw age target variance, because target residualization is skipped.
                    "target_residual_variance_test_folds": (
                        target_for_scoring_variance
                    ),
                    "target_residual_max_abs_test_folds": (
                        target_for_scoring_max_abs
                    ),

                    **row,
                    **perm_out,
                }

                # Preserve the age-specific diagnostic column names from
                # the previous age spin-off script for compatibility.
                if target_name == "age":
                    result_row.update({
                        "age_target_residual_variance": (
                            target_for_scoring_variance
                        ),
                        "age_target_residual_max_abs": (
                            target_for_scoring_max_abs
                        ),
                    })

                results.append(result_row)

            # ------------------------------------------------
            # Checkpoint save after each IDP × approach
            # ------------------------------------------------
            res_partial = pd.DataFrame(results)

            if not res_partial.empty:
                res_partial["Approach"] = pd.Categorical(
                    res_partial["Approach"],
                    categories=approaches,
                    ordered=True,
                )

                res_partial = (
                    res_partial
                    .sort_values(["idp_file", "Approach", "iteration"])
                    .reset_index(drop=True)
                )

                res_partial.to_csv(out_csv, index=False)

                print(
                    f"    [CHECKPOINT SAVED] {out_csv} "
                    f"| rows so far: {res_partial.shape[0]}"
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
        .sort_values(["idp_file", "Approach", "iteration"])
        .reset_index(drop=True)
    )

    res.to_csv(out_csv, index=False)

    print(f"\nSaved: {out_csv}")
    print(f"Shape: {res.shape}")

    # Compact summary
    summary_agg = {
        "k_pca": ("k_pca", "first"),
        "k_pca_min": ("k_pca_min", "first"),
        "k_pca_max": ("k_pca_max", "first"),
        "n_total_pca": ("n_total_pca", "first"),
        "n_control_pca": ("n_control_pca", "first"),
        "n_case_prediction": ("n_case_prediction", "first"),
        "mean_r2": ("r2", "mean"),
        "sd_r2": ("r2", "std"),
        "perm_mean_r2": ("perm_mean_r2", "first"),
        "perm_pvalue": ("perm_pvalue", "first"),
        "target_residual_variance_test_folds": (
            "target_residual_variance_test_folds",
            "first",
        ),
        "target_residual_max_abs_test_folds": (
            "target_residual_max_abs_test_folds",
            "first",
        ),
        "target_residualization_applied": (
            "target_residualization_applied",
            "first",
        ),
        "x_residualization_before_pca": (
            "x_residualization_before_pca",
            "first",
        ),
    }

    if target_name == "age":
        summary_agg.update({
            "age_target_residual_variance": (
                "age_target_residual_variance",
                "first",
            ),
            "age_target_residual_max_abs": (
                "age_target_residual_max_abs",
                "first",
            ),
        })

    summary = (
        res
        .groupby(["target", "idp_file", "Approach"], observed=True)
        .agg(**summary_agg)
        .reset_index()
    )

    print("\nSummary:")
    print(summary.to_string(index=False))

    return res


# ============================================================
# Run HAMD, SHAPS, and age age+sex-controlled analyses
# ============================================================
all_target_results_age_sex_control = {}

for target_name, cfg in TARGET_CONFIG.items():
    all_target_results_age_sex_control[target_name] = (
        run_target_prediction_age_sex_control(
            target_name=target_name,
            target_col=cfg["target_col"],
            clinical_csv=cfg["clinical_csv"],
            out_csv=cfg["out_csv"],
            target_residualization_label=cfg[
                "target_residualization_label"
            ],
            residualize_target=cfg["residualize_target"],
        )
    )

