#!/usr/bin/env python3

import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# =========================
# Paths/settings
# =========================

base_dir = "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/rfmri_regularization"
out_dir = f"{base_dir}/figure"
os.makedirs(out_dir, exist_ok=True)

meta = ["mr_id", "source_dataset", "study"]

lams = ["0p01", "0p05", "0p1", "0p5", "1", "2", "3", "4", "5", "10"]

lam_name = {
    "0p01": "0.01",
    "0p05": "0.05",
    "0p1": "0.1",
    "0p5": "0.5",
    "1": "1",
    "2": "2",
    "3": "3",
    "4": "4",
    "5": "5",
    "10": "10",
}

lam_order = [lam_name[x] for x in lams]

# Use lambda 0.01 group-average partial connectivity as reference
REFERENCE_LAM = "0p01"
REFERENCE_LAM_NAME = lam_name[REFERENCE_LAM]

atlases = {
    "ICA25": {
        "title": "HCP-YA-derived 25 Independent\nComponent Analysis (ICA25)",
        "panel": "a",
        "partial": "partial_corr_ICA25_lambda{lam}.csv",
    },
    "Bilat_HCP2016FS": {
        "title": "Bilateralized HCP-MMP1.0\nand 19 ASEG (Bilat_HCP2016FS)",
        "panel": "b",
        "partial": "bilat_partial_corr_HCP2016FS_lambda{lam}.csv",
    },
    "ICA200": {
        "title": "HCP-YA-derived 200 Independent\nComponent Analysis (ICA200)",
        "panel": "c",
        "partial": "partial_corr_ICA200_lambda{lam}.csv",
    },
    "HCP2016FS": {
        "title": "HCP-MMP1.0\nand 19 ASEG (HCP2016FS)",
        "panel": "d",
        "partial": "partial_corr_HCP2016FS_lambda{lam}.csv",
    },
}

plot_order = ["ICA25", "Bilat_HCP2016FS", "ICA200", "HCP2016FS"]


# =========================
# Helper functions
# =========================

def upper_cols(cols):
    keep = []

    for c in cols:
        m = re.match(r"[A-Za-z]+(\d+)-[A-Za-z]+(\d+)$", c)

        if m and int(m.group(1)) < int(m.group(2)):
            keep.append(c)

    return keep


def rowcorr(x, y):
    """
    Row-wise Pearson correlation.

    x: subjects x edges
    y: group-average edge vector
    """
    x = x.astype(float)
    y = y.astype(float)

    x = x - np.nanmean(x, axis=1, keepdims=True)
    y = y - np.nanmean(y)

    denom = np.sqrt(np.nansum(x ** 2, axis=1)) * np.sqrt(np.nansum(y ** 2))
    r = np.nansum(x * y, axis=1) / denom
    r[denom == 0] = np.nan

    return r


# =========================
# Compute correlations
# =========================

all_res = []

for atlas, info in atlases.items():

    print(f"\n=== {atlas} ===")

    # ---------------------------------------------------------
    # Load lambda 0.01 partial connectivity as group reference
    # ---------------------------------------------------------
    ref_file = f"{base_dir}/{info['partial'].format(lam=REFERENCE_LAM)}"

    if not os.path.exists(ref_file):
        print(f"  [WARN] Missing reference file: {ref_file}")
        continue

    ref = pd.read_csv(ref_file)
    edges = upper_cols(ref.columns)

    if len(edges) == 0:
        print(
            f"  [WARN] No upper-triangle edge columns found "
            f"in reference lambda={REFERENCE_LAM_NAME}"
        )
        continue

    # Group-average partial connectivity at lambda 0.01
    group_partial_ref = ref[edges].mean(axis=0).values

    print(
        f"Using {len(edges):,} upper-triangle edges | "
        f"reference = group-average partial connectivity, "
        f"lambda={REFERENCE_LAM_NAME}"
    )

    for lam in lams:

        pfile = f"{base_dir}/{info['partial'].format(lam=lam)}"

        if not os.path.exists(pfile):
            print(f"  [WARN] Missing file for lambda={lam_name[lam]}: {pfile}")
            continue

        part = pd.read_csv(pfile, usecols=meta + edges)

        # Correlate each individual partial-connectivity map
        # with the group-average partial-connectivity map from lambda 0.01
        r = rowcorr(part[edges].values, group_partial_ref)

        all_res.append(pd.DataFrame({
            "atlas": atlas,
            "atlas_title": info["title"],
            "panel": info["panel"],
            "lambda": lam_name[lam],
            "lambda_label": lam,
            "reference_lambda": REFERENCE_LAM_NAME,
            "reference": "group_average_partial_connectivity_lambda_0p01",
            "r": r,
            "mr_id": part["mr_id"].values,
            "source_dataset": part["source_dataset"].values,
            "study": part["study"].values,
        }))

        print(
            f"lambda={lam_name[lam]} | "
            f"mean r={np.nanmean(r):.4f} | "
            f"median r={np.nanmedian(r):.4f}"
        )


if not all_res:
    raise RuntimeError("No results were generated. Check input paths/files.")

res = pd.concat(all_res, ignore_index=True)

res_csv = f"{out_dir}/regularization_lambda_vs_group_partial_corr_lambda0p01_subjectwise.csv"
res.to_csv(res_csv, index=False)
print(f"\nSaved: {res_csv}")


# =========================
# Pretty plot
# =========================

sns.set_theme(
    context="paper",
    style="whitegrid",
    font="Arial",
    rc={
        "axes.linewidth": 0.8,
        "axes.edgecolor": "black",
        "grid.linewidth": 0.4,
        "grid.alpha": 0.35,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    },
)

palette = sns.color_palette("twilight", n_colors=len(lam_order))

fig, axes = plt.subplots(
    2,
    2,
    figsize=(13.5, 9.5),
    sharex=True,
    sharey=True,
)

axes = axes.ravel()

for ax, atlas in zip(axes, plot_order):

    sub = res[res["atlas"] == atlas].copy()
    info = atlases[atlas]

    sns.violinplot(
        data=sub,
        x="lambda",
        y="r",
        order=lam_order,
        palette=palette,
        inner=None,
        cut=0,
        linewidth=0.7,
        saturation=0.9,
        ax=ax,
    )

    for coll in ax.collections:
        coll.set_alpha(0.8)

    sns.stripplot(
        data=sub,
        x="lambda",
        y="r",
        order=lam_order,
        color="black",
        size=1.8,
        alpha=0.28,
        jitter=0.22,
        linewidth=0,
        ax=ax,
    )

    # Reference threshold at r = 0.5
    ax.axhline(
        y=0.5,
        color="darkgrey",
        linestyle="--",
        linewidth=1.1,
        zorder=1,
    )

    # Median line
    median_df = (
        sub.groupby("lambda", observed=True)["r"]
        .median()
        .reindex(lam_order)
        .reset_index()
    )

    ax.plot(
        np.arange(len(lam_order)),
        median_df["r"],
        color="black",
        marker="o",
        markersize=4.2,
        linewidth=1.5,
        zorder=10,
    )

    # Panel label
    ax.text(
        -0.12,
        1.08,
        info["panel"],
        transform=ax.transAxes,
        fontsize=16,
        fontweight="bold",
        va="top",
        ha="left",
    )

    ax.set_title(
        info["title"],
        fontsize=11,
        fontweight="bold",
        pad=8,
    )

    ax.set_ylim(0, 1)
    ax.set_xlabel(r"Ridge regularization strength, $\lambda$", fontsize=10)
    ax.set_ylabel("")

    ax.set_xticklabels(lam_order, fontsize=9)
    ax.tick_params(axis="y", labelsize=9)

    ax.grid(axis="y", alpha=0.35)
    ax.grid(axis="x", visible=False)

    sns.despine(ax=ax, top=True, right=True)

axes[0].set_ylabel(
    "Pearson's r with group-average\npartial connectivity (lambda = 0.01)",
    fontsize=10,
)

axes[2].set_ylabel(
    "Pearson's r with group-average\npartial connectivity (lambda = 0.01)",
    fontsize=10,
)

fig.suptitle(
    "Regularization strength and similarity to group-average partial connectivity",
    fontsize=15,
    fontweight="bold",
    y=0.985,
)

fig.text(
    0.5,
    0.015,
    "Each dot represents one subject. Correlations were computed between individual partial-connectivity maps at each lambda "
    "and the group-average partial-connectivity map estimated at lambda = 0.01.",
    ha="center",
    fontsize=9,
)

plt.tight_layout(rect=[0.02, 0.04, 1, 0.955])

png = f"{out_dir}/regularization_strength_group_partial_connectivity_lambda0p01_similarity_violin.png"
pdf = f"{out_dir}/regularization_strength_group_partial_connectivity_lambda0p01_similarity_violin.pdf"

plt.savefig(png, dpi=600, bbox_inches="tight")
plt.savefig(pdf, bbox_inches="tight")

print(f"Saved: {png}")
print(f"Saved: {pdf}")
