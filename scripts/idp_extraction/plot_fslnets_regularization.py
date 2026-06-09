#!/usr/bin/env python3

import os, re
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

atlases = {
    "ICA25": {
        "title": "HCP-YA-derived 25 Independent\nComponent Analysis (ICA25)",
        "panel": "a",
        "full": "full_corr_ICA25.csv",
        "partial": "partial_corr_ICA25_lambda{lam}.csv",
    },
    "Bilat_HCP2016FS": {
        "title": "Bilateralized HCP-MMP1.0\nand 19 ASEG (Bilat_HCP2016FS)",
        "panel": "b",
        "full": "bilat_full_corr_HCP2016FS.csv",
        "partial": "bilat_partial_corr_HCP2016FS_lambda{lam}.csv",
    },
    "ICA200": {
        "title": "HCP-YA-derived 200 Independent\nComponent Analysis (ICA200)",
        "panel": "c",
        "full": "full_corr_ICA200.csv",
        "partial": "partial_corr_ICA200_lambda{lam}.csv",
    },
    "HCP2016FS": {
        "title": "HCP-MMP1.0\nand 19 ASEG (HCP2016FS)",
        "panel": "d",
        "full": "full_corr_HCP2016FS.csv",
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
    x = x.astype(float)
    y = y.astype(float)

    x = x - np.nanmean(x, axis=1, keepdims=True)
    y = y - np.nanmean(y)

    denom = np.sqrt(np.nansum(x**2, axis=1)) * np.sqrt(np.nansum(y**2))
    r = np.nansum(x * y, axis=1) / denom
    r[denom == 0] = np.nan

    return r


def make_id(df):
    return (
        df["mr_id"].astype(str)
        + "||"
        + df["source_dataset"].astype(str)
        + "||"
        + df["study"].astype(str)
    )


# =========================
# Compute correlations
# =========================

all_res = []

for atlas, info in atlases.items():

    print(f"\n=== {atlas} ===")

    full = pd.read_csv(f"{base_dir}/{info['full']}")
    edges = upper_cols(full.columns)

    print(f"Using {len(edges):,} upper-triangle edges")

    group_full = full[edges].mean(axis=0).values
    full_id = make_id(full)

    for lam in lams:

        pfile = f"{base_dir}/{info['partial'].format(lam=lam)}"
        part = pd.read_csv(pfile, usecols=meta + edges)
        part_id = make_id(part)

        # Align rows if needed
        if list(part_id) != list(full_id):
            part["id"] = part_id
            part = part.set_index("id").loc[list(full_id)].reset_index(drop=True)

        r = rowcorr(part[edges].values, group_full)

        all_res.append(pd.DataFrame({
            "atlas": atlas,
            "atlas_title": info["title"],
            "panel": info["panel"],
            "lambda": lam_name[lam],
            "lambda_label": lam,
            "r": r,
            "mr_id": full["mr_id"].values,
            "source_dataset": full["source_dataset"].values,
            "study": full["study"].values,
        }))

        print(
            f"lambda={lam_name[lam]} | "
            f"mean r={np.nanmean(r):.4f} | "
            f"median r={np.nanmedian(r):.4f}"
        )


res = pd.concat(all_res, ignore_index=True)

res_csv = f"{out_dir}/regularization_lambda_vs_group_full_corr_subjectwise.csv"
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
    2, 2,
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
        alpha=0.8,
        ax=ax,
    )

    # Make violin alpha around 0.8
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

    # Reference line at r = 0.5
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

axes[0].set_ylabel("Pearson's coefficient with full_corr", fontsize=10)
axes[2].set_ylabel("Pearson's coefficient with full_corr", fontsize=10)

fig.suptitle(
    "Regularization strength and group-level full connectivity similarity",
    fontsize=15,
    fontweight="bold",
    y=0.985,
)

fig.text(
    0.5,
    0.015,
    "Each dot represents one subject; correlations were computed using upper-triangle edges only, excluding diagonal entries.",
    ha="center",
    fontsize=9,
)

plt.tight_layout(rect=[0.02, 0.04, 1, 0.955])

png = f"{out_dir}/regularization_strength_group_full_connectivity_similarity_violin.png"
pdf = f"{out_dir}/regularization_strength_group_full_connectivity_similarity_violin.pdf"

plt.savefig(png, dpi=600, bbox_inches="tight")
plt.savefig(pdf, bbox_inches="tight")

print(f"Saved: {png}")
print(f"Saved: {pdf}")
