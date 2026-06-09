#!/usr/bin/env python3

import os
import glob
import shutil
import numpy as np
import pandas as pd
from fsl import nets

datasets = ["ANXPE", "BANDA", "MDD", "STACT"]
study_map = {"ANXPE": "DAM", "BANDA": "BANDA", "MDD": "MDD", "STACT": "DES"}

ica_dims = [25, 200]
lambda_vals = [0.01, 0.05, 0.1, 0.5, 1, 2, 3, 4, 5, 10]

base_dir = "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/rfmri_dual_regression"
out_dir = "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/rfmri_regularization"
os.makedirs(out_dir, exist_ok=True)


def load_csv_ts(path, dim):
    ts = pd.read_csv(path).values

    # FSLNets expects timepoints x components
    if ts.shape[0] == dim:
        ts = ts.T
    elif ts.shape[1] != dim:
        raise ValueError(f"{path}: expected one dimension = {dim}, got {ts.shape}")

    return ts


def amp_cols(dim):
    return [f"ic{i}" for i in range(1, dim + 1)]


def matrix_cols(dim):
    return [f"ic{i}-ic{j}" for i in range(1, dim + 1) for j in range(1, dim + 1)]


def save_netmat(netmat, metadata, out_path, cols):
    if netmat.shape[1] != len(cols):
        raise ValueError(
            f"Column mismatch for {out_path}: "
            f"netmat has {netmat.shape[1]} columns, expected {len(cols)}"
        )

    df = pd.DataFrame(netmat, columns=cols)
    df = pd.concat([pd.DataFrame(metadata), df], axis=1)
    df.to_csv(out_path, index=False)
    print(f"Saved {out_path} | shape={df.shape}")


for dim in ica_dims:

    print(f"\n=== ICA{dim} ===")

    metadata = []

    tmp_dir = os.path.join(out_dir, f"_tmp_pooled_ICA{dim}")

    if os.path.exists(tmp_dir):
        shutil.rmtree(tmp_dir)

    os.makedirs(tmp_dir, exist_ok=True)

    for dataset in datasets:
        dir_path = f"{base_dir}/ica{dim}/CCF_{dataset}_STG"

        if dataset == "MDD":
            files = sorted(glob.glob(f"{dir_path}/*_01_MR_ts.csv"))
        else:
            files = sorted(glob.glob(f"{dir_path}/*_ts.csv"))

        print(f"{dataset}: {len(files)} files")

        for f in files:
            filename = os.path.basename(f)
            mr_id = filename.replace("_ts.csv", "")

            # Make temporary filename unique across studies
            tmp_name = f"{dataset}__{mr_id}_ts.txt"
            tmp_path = os.path.join(tmp_dir, tmp_name)

            ts = load_csv_ts(f, dim)
            np.savetxt(tmp_path, ts, fmt="%.8f")

            metadata.append({
                "tmp_file": tmp_name,
                "mr_id": mr_id,
                "source_dataset": dataset,
                "study": study_map[dataset],
            })

    if len(metadata) == 0:
        print(f"No files found for ICA{dim}; skipping.")
        continue

    # Match metadata order to FSLNets loading order
    metadata = sorted(metadata, key=lambda x: x["tmp_file"])

    # Remove tmp_file from final output metadata
    output_metadata = [
        {
            "mr_id": row["mr_id"],
            "source_dataset": row["source_dataset"],
            "study": row["study"],
        }
        for row in metadata
    ]

    print(f"Total pooled subjects: {len(output_metadata)}")
    print("First subject:", output_metadata[0])
    print(f"Temporary pooled dir: {tmp_dir}")

    # TR is not used for amp/corr/ridgep, but nets.load requires it.
    ts_all = nets.load(tmp_dir, 1.0, varnorm=0)

    save_netmat(
        nets.netmats(ts_all, "amp"),
        output_metadata,
        f"{out_dir}/amp_ICA{dim}.csv",
        amp_cols(dim)
    )

    save_netmat(
        nets.netmats(ts_all, "corr", True),
        output_metadata,
        f"{out_dir}/full_corr_ICA{dim}.csv",
        matrix_cols(dim)
    )

    for lam in lambda_vals:
        lam_label = str(lam).replace(".", "p")

        save_netmat(
            nets.netmats(ts_all, "ridgep", True, lam),
            output_metadata,
            f"{out_dir}/partial_corr_ICA{dim}_lambda{lam_label}.csv",
            matrix_cols(dim)
        )

    print(f"Finished ICA{dim}")

print("\nDone.")
