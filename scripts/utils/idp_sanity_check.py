#!/usr/bin/env python3

"""
Systematic post-extraction sanity check for HARMONY unharmonized IDP CSVs.

This script processes exactly the 27 selected IDP files under:
    /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/5_idp/unharmonized/

It creates:
    /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/5_idp/unharmonized/idp_sanity_check/

Outputs include:
    tables/
        file_summary.csv
        metadata_qc_summary.csv
        subject_counts_by_study.csv
        feature_qc_summary.csv
        missingness_by_subject.csv
        missingness_by_feature.csv
        pca_scores_all_files.csv
        pca_explained_variance.csv
        pca_outlier_subjects.csv
        subject_file_presence.csv
        subject_overlap_summary.csv
        cross_metric_consistency.csv
        red_flag_summary.csv

    figures/
        pca/
        pc1_by_study/
        hierarchical_clustering/
        missingness/
        cross_metric_consistency/

Important behavior:
    - If a CSV is missing src_subject_id, it is automatically created from mr_id
      by removing "_MR".
    - The original input CSV is NOT modified.
    - The standardized src_subject_id appears only in QC-derived outputs.
"""

# ============================================================
# Imports
# ============================================================

from pathlib import Path
import gc
import warnings

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from sklearn.decomposition import PCA
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.stats import pearsonr

warnings.filterwarnings("ignore")


# ============================================================
# Configuration
# ============================================================

INPUT_DIR = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/5_idp/unharmonized"
)

QC_DIR = INPUT_DIR / "idp_sanity_check"

TABLE_DIR = QC_DIR / "tables"
FIG_DIR = QC_DIR / "figures"

PCA_FIG_DIR = FIG_DIR / "pca"
PC1_FIG_DIR = FIG_DIR / "pc1_by_study"
CLUSTER_FIG_DIR = FIG_DIR / "hierarchical_clustering"
MISSING_FIG_DIR = FIG_DIR / "missingness"
CONSISTENCY_FIG_DIR = FIG_DIR / "cross_metric_consistency"

for d in [
    QC_DIR,
    TABLE_DIR,
    FIG_DIR,
    PCA_FIG_DIR,
    PC1_FIG_DIR,
    CLUSTER_FIG_DIR,
    MISSING_FIG_DIR,
    CONSISTENCY_FIG_DIR,
]:
    d.mkdir(parents=True, exist_ok=True)


# ------------------------------------------------------------
# Process only these 27 files
# ------------------------------------------------------------

TARGET_FILES = [
    "amp_HCP2016FS.csv",
    "amp_ICA200.csv",
    "amp_ICA25.csv",
    "bilat_full_corr_HCP2016FS.csv",
    "bilat_partial_corr_HCP2016FS.csv",
    "cortical_myelin_HCP-MMP.csv",
    "cortical_thickness_DKT.csv",
    "cortical_thickness_HCP-MMP.csv",
    "cortical_volume_DKT.csv",
    "cortical_volume_HCP-MMP.csv",
    "fa_JHU81.csv",
    "full_corr_HCP2016FS.csv",
    "full_corr_ICA200.csv",
    "full_corr_ICA25.csv",
    "ivf_JHU81.csv",
    "md_JHU81.csv",
    "ndi_JHU81.csv",
    "odi_JHU81.csv",
    "partial_corr_HCP2016FS.csv",
    "partial_corr_ICA200.csv",
    "partial_corr_ICA25.csv",
    "skeleton_fa_JHU81.csv",
    "skeleton_ivf_JHU81.csv",
    "skeleton_md_JHU81.csv",
    "skeleton_ndi_JHU81.csv",
    "skeleton_odi_JHU81.csv",
    "subcortical_volume_FS.csv",
]


# ------------------------------------------------------------
# Metadata and study definitions
# ------------------------------------------------------------

META_COLS = ["mr_id", "study", "src_subject_id"]

EXPECTED_STUDIES = ["BANDA", "DES", "DAM", "MDD"]

STUDY_COLORS = {
    "BANDA": "#FECB3E",
    "DES": "#FC8370",
    "DAM": "#C2549D",
    "MDD": "#7E549E",
    "UNKNOWN": "#999999",
}


# ------------------------------------------------------------
# QC settings
# ------------------------------------------------------------

N_PCS = 10
OUTLIER_TOP_PERCENT = 1
MAX_SUBJECTS_FOR_CLUSTERING = 2000


# ------------------------------------------------------------
# Output table paths
# ------------------------------------------------------------

FILE_SUMMARY_OUT = TABLE_DIR / "file_summary.csv"
METADATA_QC_OUT = TABLE_DIR / "metadata_qc_summary.csv"
STUDY_COUNTS_OUT = TABLE_DIR / "subject_counts_by_study.csv"
FEATURE_QC_OUT = TABLE_DIR / "feature_qc_summary.csv"
MISSING_SUBJECT_OUT = TABLE_DIR / "missingness_by_subject.csv"
MISSING_FEATURE_OUT = TABLE_DIR / "missingness_by_feature.csv"
PCA_SCORES_OUT = TABLE_DIR / "pca_scores_all_files.csv"
PCA_EXPLAINED_OUT = TABLE_DIR / "pca_explained_variance.csv"
PCA_OUTLIER_OUT = TABLE_DIR / "pca_outlier_subjects.csv"
SUBJECT_PRESENCE_OUT = TABLE_DIR / "subject_file_presence.csv"
SUBJECT_OVERLAP_OUT = TABLE_DIR / "subject_overlap_summary.csv"
CONSISTENCY_OUT = TABLE_DIR / "cross_metric_consistency.csv"
RED_FLAG_OUT = TABLE_DIR / "red_flag_summary.csv"


# Remove old appended outputs if rerunning
for f in [
    FEATURE_QC_OUT,
    MISSING_SUBJECT_OUT,
    MISSING_FEATURE_OUT,
    PCA_SCORES_OUT,
    PCA_EXPLAINED_OUT,
    PCA_OUTLIER_OUT,
]:
    if f.exists():
        f.unlink()


# ============================================================
# Helper functions
# ============================================================

def safe_filename(name):
    """Create a filesystem-safe stem."""
    return (
        str(name)
        .replace(".csv", "")
        .replace("/", "_")
        .replace(" ", "_")
        .replace(":", "_")
    )


def append_df_to_csv(df, out_path):
    """Append DataFrame to CSV, adding header only if file does not exist."""
    if df is None or df.empty:
        return

    write_header = not out_path.exists()
    df.to_csv(
        out_path,
        mode="a",
        header=write_header,
        index=False,
    )


def load_idp_csv(path):
    """
    Load an IDP CSV, remove accidental unnamed index columns,
    and create src_subject_id from mr_id if it is missing.

    This does NOT modify the original CSV on disk.
    """
    df = pd.read_csv(path, low_memory=False)

    unnamed_cols = [c for c in df.columns if str(c).startswith("Unnamed:")]
    if unnamed_cols:
        df = df.drop(columns=unnamed_cols)

    # --------------------------------------------------------
    # Create src_subject_id if absent
    # --------------------------------------------------------
    if "src_subject_id" not in df.columns and "mr_id" in df.columns:
        new_src = (
            df["mr_id"]
            .astype(str)
            .str.replace("_MR", "", regex=False)
        )

        if "study" in df.columns:
            insert_at = list(df.columns).index("study") + 1
        else:
            insert_at = list(df.columns).index("mr_id") + 1

        df.insert(
            insert_at,
            "src_subject_id",
            new_src,
        )

    return df


def validate_metadata(df, file_name):
    """
    Check metadata columns, duplicate mr_id, study labels,
    and src_subject_id consistency.
    """
    result = {
        "file": file_name,
        "has_mr_id": "mr_id" in df.columns,
        "has_study": "study" in df.columns,
        "has_src_subject_id": "src_subject_id" in df.columns,
        "n_duplicate_mr_id": np.nan,
        "n_invalid_study": np.nan,
        "n_src_subject_id_mismatch": np.nan,
    }

    if "mr_id" in df.columns:
        result["n_duplicate_mr_id"] = int(df["mr_id"].duplicated().sum())

    if "study" in df.columns:
        result["n_invalid_study"] = int(
            (~df["study"].isin(EXPECTED_STUDIES)).sum()
        )

    if {"mr_id", "src_subject_id"}.issubset(df.columns):
        expected_src = (
            df["mr_id"]
            .astype(str)
            .str.replace("_MR", "", regex=False)
        )

        mismatch = expected_src != df["src_subject_id"].astype(str)
        result["n_src_subject_id_mismatch"] = int(mismatch.sum())

    return result


def get_feature_matrix(df):
    """
    Return feature matrix after excluding metadata columns.
    Only non-numeric columns are coerced to numeric.
    """
    feature_cols = [c for c in df.columns if c not in META_COLS]
    X = df[feature_cols].copy()

    non_numeric_cols = X.select_dtypes(exclude=[np.number]).columns.tolist()

    for col in non_numeric_cols:
        X[col] = pd.to_numeric(X[col], errors="coerce")

    return X, feature_cols


def summarize_features_vectorized(X, file_name):
    """
    Vectorized feature-wise QC summary.
    More memory-efficient than looping column by column.
    """
    n_subjects = X.shape[0]

    n_nonmissing = X.notna().sum(axis=0)
    n_missing = n_subjects - n_nonmissing
    missing_pct = (n_missing / n_subjects) * 100

    n_zero = (X == 0).sum(axis=0)
    zero_pct = (n_zero / n_subjects) * 100

    means = X.mean(axis=0, skipna=True)
    stds = X.std(axis=0, skipna=True)
    mins = X.min(axis=0, skipna=True)
    maxs = X.max(axis=0, skipna=True)

    is_all_missing = n_nonmissing == 0

    # Features with one observed value or no variance among observed values
    stds_filled = stds.fillna(0)
    is_constant = (n_nonmissing > 0) & (stds_filled == 0)

    out = pd.DataFrame({
        "file": file_name,
        "feature": X.columns,
        "n_subjects": n_subjects,
        "n_nonmissing": n_nonmissing.values,
        "n_missing": n_missing.values,
        "missing_pct": missing_pct.values,
        "n_zero": n_zero.values,
        "zero_pct": zero_pct.values,
        "is_all_missing": is_all_missing.values,
        "is_constant": is_constant.values,
        "mean": means.values,
        "std": stds.values,
        "min": mins.values,
        "max": maxs.values,
    })

    return out


def summarize_subject_missingness(df, X, file_name):
    """Subject-wise missingness summary."""
    available_meta = [c for c in META_COLS if c in df.columns]
    out = df[available_meta].copy()

    out.insert(0, "file", file_name)
    out["n_features"] = X.shape[1]
    out["n_missing_features"] = X.isna().sum(axis=1)
    out["missing_feature_pct"] = X.isna().mean(axis=1) * 100

    return out


def prepare_pca_matrix(X, feature_qc_df):
    """
    Prepare array for PCA:
      - remove all-missing features
      - remove constant features
      - median-impute NaN when needed
      - z-score standardize
    """
    keep_mask = (
        (~feature_qc_df["is_all_missing"])
        & (~feature_qc_df["is_constant"])
    )

    keep_features = feature_qc_df.loc[keep_mask, "feature"].tolist()

    if len(keep_features) == 0:
        return None, []

    X_use = X[keep_features]

    arr = X_use.to_numpy(dtype=np.float32, copy=True)

    if np.isnan(arr).any():
        medians = np.nanmedian(arr, axis=0)
        medians = np.where(np.isnan(medians), 0.0, medians)

        nan_rows, nan_cols = np.where(np.isnan(arr))
        arr[nan_rows, nan_cols] = medians[nan_cols]

    means = arr.mean(axis=0)
    stds = arr.std(axis=0)

    stds[stds == 0] = 1.0

    arr -= means
    arr /= stds

    return arr, keep_features


def run_pca_qc(df, X, feature_qc_df, file_name):
    """
    Run randomized PCA and return:
      - PCA score table
      - explained variance table
      - potential outlier table
    """
    arr, features_used = prepare_pca_matrix(X, feature_qc_df)

    if arr is None:
        print(f"[WARNING] Skipping PCA for {file_name}: no usable features.")
        return None, None, None

    n_components = min(
        N_PCS,
        arr.shape[0],
        arr.shape[1],
    )

    if n_components < 2:
        print(f"[WARNING] Skipping PCA for {file_name}: fewer than 2 usable PCs.")
        return None, None, None

    pca = PCA(
        n_components=n_components,
        svd_solver="randomized",
        random_state=42,
    )

    scores = pca.fit_transform(arr)

    pc_cols = [f"PC{i+1}" for i in range(scores.shape[1])]

    scores_df = pd.DataFrame(scores, columns=pc_cols)

    available_meta = [c for c in META_COLS if c in df.columns]
    for col in reversed(available_meta):
        scores_df.insert(0, col, df[col].values)

    scores_df.insert(0, "file", file_name)

    explained_df = pd.DataFrame({
        "file": file_name,
        "PC": pc_cols,
        "explained_variance_ratio": pca.explained_variance_ratio_,
        "explained_variance_pct": pca.explained_variance_ratio_ * 100,
        "cumulative_explained_variance_pct": (
            np.cumsum(pca.explained_variance_ratio_) * 100
        ),
    })

    # Outlier distance in top PC space
    n_outlier_pcs = min(N_PCS, scores.shape[1])
    top_scores = scores[:, :n_outlier_pcs]

    pc_means = top_scores.mean(axis=0)
    pc_stds = top_scores.std(axis=0, ddof=1)
    pc_stds[pc_stds == 0] = 1.0

    z_scores = (top_scores - pc_means) / pc_stds
    pc_distance = np.sqrt(np.sum(z_scores ** 2, axis=1))

    cutoff = np.percentile(
        pc_distance,
        100 - OUTLIER_TOP_PERCENT,
    )

    outlier_df = df[available_meta].copy()
    outlier_df.insert(0, "file", file_name)
    outlier_df["pc_distance_topPCs"] = pc_distance
    outlier_df["outlier_cutoff_top_percent"] = cutoff
    outlier_df["potential_outlier"] = pc_distance >= cutoff

    outlier_df["PC1"] = scores_df["PC1"].values
    outlier_df["PC2"] = scores_df["PC2"].values

    outlier_df = outlier_df.sort_values(
        "pc_distance_topPCs",
        ascending=False,
    )

    del arr
    gc.collect()

    return scores_df, explained_df, outlier_df


def plot_pca_scatter(scores_df, explained_df, file_stem):
    """Plot PC1 vs PC2 colored by study."""
    if scores_df is None:
        return

    if "PC1" not in scores_df.columns or "PC2" not in scores_df.columns:
        return

    pc1_var = explained_df.loc[
        explained_df["PC"] == "PC1",
        "explained_variance_pct",
    ].iloc[0]

    pc2_var = explained_df.loc[
        explained_df["PC"] == "PC2",
        "explained_variance_pct",
    ].iloc[0]

    fig, ax = plt.subplots(figsize=(7, 6))

    if "study" in scores_df.columns:
        for study in EXPECTED_STUDIES:
            sub = scores_df[scores_df["study"] == study]

            if len(sub) == 0:
                continue

            ax.scatter(
                sub["PC1"],
                sub["PC2"],
                s=24,
                alpha=0.75,
                label=study,
                color=STUDY_COLORS[study],
                edgecolor="none",
            )
    else:
        ax.scatter(
            scores_df["PC1"],
            scores_df["PC2"],
            s=24,
            alpha=0.75,
        )

    ax.axhline(0, linewidth=0.8, linestyle="--")
    ax.axvline(0, linewidth=0.8, linestyle="--")

    ax.set_xlabel(f"PC1 ({pc1_var:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({pc2_var:.1f}% variance)")
    ax.set_title(f"PCA QC: {file_stem}")

    if "study" in scores_df.columns:
        ax.legend(frameon=False, title="Study")

    fig.tight_layout()
    fig.savefig(
        PCA_FIG_DIR / f"{file_stem}_PC1_PC2_by_study.png",
        dpi=200,
    )
    plt.close(fig)


def plot_pc1_by_study(scores_df, explained_df, file_stem):
    """Plot PC1 distribution by study."""
    if scores_df is None:
        return

    if "PC1" not in scores_df.columns or "study" not in scores_df.columns:
        return

    pc1_var = explained_df.loc[
        explained_df["PC"] == "PC1",
        "explained_variance_pct",
    ].iloc[0]

    studies_present = [
        s for s in EXPECTED_STUDIES
        if s in scores_df["study"].unique()
    ]

    data = [
        scores_df.loc[
            scores_df["study"] == s,
            "PC1",
        ].dropna().values
        for s in studies_present
    ]

    fig, ax = plt.subplots(figsize=(7, 5))

    bp = ax.boxplot(
        data,
        labels=studies_present,
        patch_artist=True,
        showfliers=False,
    )

    for patch, study in zip(bp["boxes"], studies_present):
        patch.set_facecolor(STUDY_COLORS[study])
        patch.set_alpha(0.7)

    rng = np.random.default_rng(42)

    for i, study in enumerate(studies_present, start=1):
        y = scores_df.loc[
            scores_df["study"] == study,
            "PC1",
        ].dropna().values

        x = rng.normal(i, 0.045, size=len(y))

        ax.scatter(
            x,
            y,
            s=10,
            alpha=0.45,
            color=STUDY_COLORS[study],
            edgecolor="none",
        )

    ax.axhline(0, linewidth=0.8, linestyle="--")
    ax.set_xlabel("Study")
    ax.set_ylabel(f"PC1 score ({pc1_var:.1f}% variance)")
    ax.set_title(f"PC1 distribution by study: {file_stem}")

    fig.tight_layout()
    fig.savefig(
        PC1_FIG_DIR / f"{file_stem}_PC1_by_study.png",
        dpi=200,
    )
    plt.close(fig)


def plot_hierarchical_clustering(scores_df, file_stem):
    """
    Hierarchical clustering on top PC scores.
    Adds study color annotation strip under dendrogram.
    """
    if scores_df is None:
        return

    pc_cols = [c for c in scores_df.columns if c.startswith("PC")]
    pc_cols = pc_cols[:N_PCS]

    if len(pc_cols) < 2:
        return

    if len(scores_df) > MAX_SUBJECTS_FOR_CLUSTERING:
        print(
            f"[WARNING] Skipping clustering for {file_stem}: "
            f"{len(scores_df)} subjects exceeds "
            f"MAX_SUBJECTS_FOR_CLUSTERING={MAX_SUBJECTS_FOR_CLUSTERING}."
        )
        return

    X = scores_df[pc_cols].values
    Z = linkage(X, method="ward")

    fig = plt.figure(figsize=(14, 6))
    gs = fig.add_gridspec(
        2,
        1,
        height_ratios=[5, 0.35],
        hspace=0.04,
    )

    ax_d = fig.add_subplot(gs[0])

    dendro = dendrogram(
        Z,
        no_labels=True,
        color_threshold=None,
        above_threshold_color="black",
        ax=ax_d,
    )

    ax_d.set_title(
        f"Hierarchical clustering on top {len(pc_cols)} PCs: {file_stem}"
    )
    ax_d.set_ylabel("Ward distance")
    ax_d.set_xticks([])

    ax_bar = fig.add_subplot(gs[1])

    if "study" in scores_df.columns:
        leaf_order = dendro["leaves"]

        ordered_studies = (
            scores_df.iloc[leaf_order]["study"]
            .fillna("UNKNOWN")
            .tolist()
        )

        color_values = [
            STUDY_COLORS.get(study, STUDY_COLORS["UNKNOWN"])
            for study in ordered_studies
        ]

        color_array = np.array([
            matplotlib.colors.to_rgb(c)
            for c in color_values
        ]).reshape(1, len(color_values), 3)

        ax_bar.imshow(color_array, aspect="auto")
        ax_bar.set_xticks([])
        ax_bar.set_yticks([])

        legend_handles = [
            Patch(facecolor=STUDY_COLORS[s], label=s)
            for s in EXPECTED_STUDIES
            if s in scores_df["study"].unique()
        ]

        ax_d.legend(
            handles=legend_handles,
            title="Study",
            frameon=False,
            loc="upper right",
        )
    else:
        ax_bar.axis("off")

    fig.tight_layout()
    fig.savefig(
        CLUSTER_FIG_DIR / f"{file_stem}_hierarchical_clustering_topPCs.png",
        dpi=200,
        bbox_inches="tight",
    )
    plt.close(fig)


def plot_feature_missingness(feature_qc_df, file_stem, top_n=30):
    """Plot top missing features if any missingness exists."""
    if feature_qc_df.empty:
        return

    plot_df = (
        feature_qc_df
        .sort_values("missing_pct", ascending=False)
        .head(top_n)
        .copy()
    )

    if plot_df["missing_pct"].max() == 0:
        return

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.barh(
        plot_df["feature"][::-1],
        plot_df["missing_pct"][::-1],
    )

    ax.set_xlabel("Missing values (%)")
    ax.set_ylabel("Feature")
    ax.set_title(f"Top feature missingness: {file_stem}")

    fig.tight_layout()
    fig.savefig(
        MISSING_FIG_DIR / f"{file_stem}_feature_missingness.png",
        dpi=200,
    )
    plt.close(fig)


def compute_subject_global_mean(df, X):
    """Compute subject-wise mean across features."""
    available_meta = [c for c in META_COLS if c in df.columns]
    out = df[available_meta].copy()
    out["global_feature_mean"] = X.mean(axis=1, skipna=True)
    return out


def run_cross_metric_consistency(global_mean_by_file):
    """
    Compare related metrics using subject-level global means.
    Save scatter plots and a CSV summary.
    """
    pairs = [
        (
            "fa_JHU81.csv",
            "skeleton_fa_JHU81.csv",
            "FA mean: non-skeleton vs skeleton",
        ),
        (
            "md_JHU81.csv",
            "skeleton_md_JHU81.csv",
            "MD mean: non-skeleton vs skeleton",
        ),
        (
            "ndi_JHU81.csv",
            "skeleton_ndi_JHU81.csv",
            "NDI mean: non-skeleton vs skeleton",
        ),
        (
            "odi_JHU81.csv",
            "skeleton_odi_JHU81.csv",
            "ODI mean: non-skeleton vs skeleton",
        ),
        (
            "ivf_JHU81.csv",
            "skeleton_ivf_JHU81.csv",
            "IVF mean: non-skeleton vs skeleton",
        ),
        (
            "cortical_thickness_DKT.csv",
            "cortical_thickness_HCP-MMP.csv",
            "Thickness: DKT vs HCP-MMP",
        ),
        (
            "cortical_volume_DKT.csv",
            "cortical_volume_HCP-MMP.csv",
            "Volume: DKT vs HCP-MMP",
        ),
    ]

    rows = []

    for left_file, right_file, description in pairs:

        if left_file not in global_mean_by_file:
            print(f"[WARNING] Missing global mean for {left_file}; skipping consistency check.")
            continue

        if right_file not in global_mean_by_file:
            print(f"[WARNING] Missing global mean for {right_file}; skipping consistency check.")
            continue

        left_df = global_mean_by_file[left_file].copy()
        right_df = global_mean_by_file[right_file].copy()

        left_df = left_df.rename(
            columns={"global_feature_mean": "left_global_mean"}
        )

        right_df = right_df.rename(
            columns={"global_feature_mean": "right_global_mean"}
        )

        merged = left_df.merge(
            right_df[["mr_id", "right_global_mean"]],
            on="mr_id",
            how="inner",
        )

        merged = merged.dropna(
            subset=["left_global_mean", "right_global_mean"]
        )

        if len(merged) >= 3:
            r, p = pearsonr(
                merged["left_global_mean"],
                merged["right_global_mean"],
            )
        else:
            r, p = np.nan, np.nan

        rows.append({
            "description": description,
            "left_file": left_file,
            "right_file": right_file,
            "n_overlap_subjects": len(merged),
            "pearson_r": r,
            "pearson_p": p,
        })

        fig, ax = plt.subplots(figsize=(6, 5))

        if "study" in merged.columns:
            for study in EXPECTED_STUDIES:
                sub = merged[merged["study"] == study]

                if len(sub) == 0:
                    continue

                ax.scatter(
                    sub["left_global_mean"],
                    sub["right_global_mean"],
                    s=24,
                    alpha=0.7,
                    color=STUDY_COLORS[study],
                    label=study,
                    edgecolor="none",
                )
        else:
            ax.scatter(
                merged["left_global_mean"],
                merged["right_global_mean"],
                s=24,
                alpha=0.7,
            )

        ax.set_xlabel(left_file.replace(".csv", ""))
        ax.set_ylabel(right_file.replace(".csv", ""))
        ax.set_title(
            f"{description}\nPearson r = {r:.3f}, n = {len(merged)}"
        )

        if "study" in merged.columns:
            ax.legend(frameon=False, title="Study")

        fig.tight_layout()
        fig.savefig(
            CONSISTENCY_FIG_DIR / f"{safe_filename(description)}.png",
            dpi=200,
        )
        plt.close(fig)

    consistency_df = pd.DataFrame(rows)
    consistency_df.to_csv(CONSISTENCY_OUT, index=False)

    return consistency_df


# ============================================================
# Main processing
# ============================================================

def main():

    print("=" * 100)
    print("Starting IDP sanity check")
    print("=" * 100)
    print(f"Input directory: {INPUT_DIR}")
    print(f"QC output directory: {QC_DIR}")
    print("")

    file_summary_rows = []
    metadata_qc_rows = []
    study_count_rows = []

    subject_presence_rows = []
    global_mean_by_file = {}

    files_found = 0
    files_missing = []

    for file_name in TARGET_FILES:

        path = INPUT_DIR / file_name

        if not path.exists():
            print(f"[WARNING] Missing target file: {path}")
            files_missing.append(file_name)
            continue

        files_found += 1

        print("")
        print("=" * 100)
        print(f"Processing: {file_name}")
        print("=" * 100)

        df = load_idp_csv(path)
        X, feature_cols = get_feature_matrix(df)

        print(f"Rows: {df.shape[0]}")
        print(f"Feature columns: {len(feature_cols)}")
        print(f"Has src_subject_id after loading: {'src_subject_id' in df.columns}")

        # ----------------------------------------------------
        # File summary
        # ----------------------------------------------------
        file_summary_rows.append({
            "file": file_name,
            "n_rows": df.shape[0],
            "n_total_columns": df.shape[1],
            "n_feature_columns": len(feature_cols),
            "n_metadata_columns_present": sum(c in df.columns for c in META_COLS),
        })

        # ----------------------------------------------------
        # Metadata QC
        # ----------------------------------------------------
        metadata_qc_rows.append(
            validate_metadata(df, file_name)
        )

        # ----------------------------------------------------
        # Study counts
        # ----------------------------------------------------
        if "study" in df.columns:
            study_counts = df["study"].value_counts(dropna=False).to_dict()
        else:
            study_counts = {}

        study_row = {"file": file_name}

        for study in EXPECTED_STUDIES:
            study_row[study] = int(study_counts.get(study, 0))

        study_row["UNKNOWN_or_missing"] = int(
            sum(
                v for k, v in study_counts.items()
                if k not in EXPECTED_STUDIES
            )
        )

        study_count_rows.append(study_row)

        # ----------------------------------------------------
        # Feature QC
        # ----------------------------------------------------
        feature_qc_df = summarize_features_vectorized(X, file_name)
        append_df_to_csv(feature_qc_df, FEATURE_QC_OUT)

        missing_feature_df = feature_qc_df[
            ["file", "feature", "n_missing", "missing_pct"]
        ].copy()
        append_df_to_csv(missing_feature_df, MISSING_FEATURE_OUT)

        # ----------------------------------------------------
        # Subject missingness
        # ----------------------------------------------------
        subject_missing_df = summarize_subject_missingness(
            df,
            X,
            file_name,
        )
        append_df_to_csv(subject_missing_df, MISSING_SUBJECT_OUT)

        # ----------------------------------------------------
        # Global subject means for cross-metric QC
        # ----------------------------------------------------
        global_mean_by_file[file_name] = compute_subject_global_mean(df, X)

        # ----------------------------------------------------
        # Subject presence records
        # ----------------------------------------------------
        if "mr_id" in df.columns:
            temp = df[["mr_id"]].drop_duplicates().copy()
            temp["file"] = file_name
            temp["present"] = 1
            subject_presence_rows.append(temp)

        # ----------------------------------------------------
        # PCA QC
        # ----------------------------------------------------
        scores_df, explained_df, outlier_df = run_pca_qc(
            df=df,
            X=X,
            feature_qc_df=feature_qc_df,
            file_name=file_name,
        )

        append_df_to_csv(scores_df, PCA_SCORES_OUT)
        append_df_to_csv(explained_df, PCA_EXPLAINED_OUT)
        append_df_to_csv(outlier_df, PCA_OUTLIER_OUT)

        # ----------------------------------------------------
        # Figures
        # ----------------------------------------------------
        file_stem = safe_filename(file_name)

        plot_pca_scatter(scores_df, explained_df, file_stem)
        plot_pc1_by_study(scores_df, explained_df, file_stem)
        plot_hierarchical_clustering(scores_df, file_stem)
        plot_feature_missingness(feature_qc_df, file_stem)

        # ----------------------------------------------------
        # Clean memory
        # ----------------------------------------------------
        del df
        del X
        del feature_qc_df
        del missing_feature_df
        del subject_missing_df
        del scores_df
        del explained_df
        del outlier_df

        gc.collect()

    # ========================================================
    # Save small summary tables
    # ========================================================

    file_summary_df = pd.DataFrame(file_summary_rows)
    metadata_qc_df = pd.DataFrame(metadata_qc_rows)
    study_counts_df = pd.DataFrame(study_count_rows)

    file_summary_df.to_csv(FILE_SUMMARY_OUT, index=False)
    metadata_qc_df.to_csv(METADATA_QC_OUT, index=False)
    study_counts_df.to_csv(STUDY_COUNTS_OUT, index=False)

    # ========================================================
    # Subject presence matrix
    # ========================================================

    if subject_presence_rows:
        subject_presence_long = pd.concat(
            subject_presence_rows,
            ignore_index=True,
        )

        subject_presence_matrix = (
            subject_presence_long
            .pivot_table(
                index="mr_id",
                columns="file",
                values="present",
                fill_value=0,
                aggfunc="max",
            )
            .reset_index()
        )

        subject_presence_matrix.to_csv(
            SUBJECT_PRESENCE_OUT,
            index=False,
        )

        file_cols = [
            c for c in subject_presence_matrix.columns
            if c != "mr_id"
        ]

        overlap_summary_df = pd.DataFrame({
            "file": file_cols,
            "n_subjects_present": [
                int(subject_presence_matrix[c].sum())
                for c in file_cols
            ],
        }).sort_values(
            "n_subjects_present",
            ascending=False,
        )

        overlap_summary_df.to_csv(
            SUBJECT_OVERLAP_OUT,
            index=False,
        )

    # ========================================================
    # Cross-metric consistency
    # ========================================================

    consistency_df = run_cross_metric_consistency(
        global_mean_by_file
    )

    # ========================================================
    # Red flag summary
    # ========================================================

    red_flags = []

    if not metadata_qc_df.empty:
        for _, row in metadata_qc_df.iterrows():
            red_flags.append({
                "file": row["file"],
                "issue": "duplicate_mr_id",
                "count": row["n_duplicate_mr_id"],
            })

            red_flags.append({
                "file": row["file"],
                "issue": "invalid_study_label",
                "count": row["n_invalid_study"],
            })

            red_flags.append({
                "file": row["file"],
                "issue": "src_subject_id_mismatch",
                "count": row["n_src_subject_id_mismatch"],
            })

    # Read feature QC combined output only for compact red flag summary
    if FEATURE_QC_OUT.exists():
        feature_all = pd.read_csv(FEATURE_QC_OUT)

        feature_red_flags = pd.DataFrame({
            "file": [
                "__ALL_FILES__",
                "__ALL_FILES__",
            ],
            "issue": [
                "n_all_missing_features",
                "n_constant_features",
            ],
            "count": [
                int(feature_all["is_all_missing"].sum()),
                int(feature_all["is_constant"].sum()),
            ],
        })

        red_flags_df = pd.concat(
            [pd.DataFrame(red_flags), feature_red_flags],
            ignore_index=True,
        )
    else:
        red_flags_df = pd.DataFrame(red_flags)

    red_flags_df.to_csv(RED_FLAG_OUT, index=False)

    # ========================================================
    # Final report
    # ========================================================

    print("")
    print("=" * 100)
    print("IDP sanity check completed")
    print("=" * 100)
    print(f"Target files expected: {len(TARGET_FILES)}")
    print(f"Target files found:    {files_found}")
    print(f"Target files missing:  {len(files_missing)}")

    if files_missing:
        print("")
        print("Missing files:")
        for f in files_missing:
            print(f"  - {f}")

    print("")
    print(f"QC tables saved to:   {TABLE_DIR}")
    print(f"QC figures saved to:  {FIG_DIR}")
    print("")


if __name__ == "__main__":
    main()
