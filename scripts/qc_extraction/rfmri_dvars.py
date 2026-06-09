#!/usr/bin/env python3

from pathlib import Path
import csv
import numpy as np
import nibabel as nib

# ============================================================
# Paths
# ============================================================

INPUT_GLOB = (
    "/ceph/intradb/archive/CinaB/"
    "CCF_*_STG/*/MNINonLinear/Results/rfMRI_REST/"
    "rfMRI_REST_Atlas_MSMAll_hp0_clean_rclean_tclean.dtseries.nii"
)

OUT_CSV = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/"
    "output/2_qc/functional_dvars.csv"
)

# ============================================================
# Helpers
# ============================================================

def parse_mr_id_and_study(fp: Path):
    """
    Expected path:
    /ceph/intradb/archive/CinaB/CCF_BANDA_STG/<mr_id>/MNINonLinear/Results/...
    """
    parts = fp.parts

    ccf_part = next((p for p in parts if p.startswith("CCF_") and p.endswith("_STG")), None)
    study = ccf_part.replace("CCF_", "").replace("_STG", "") if ccf_part else "UNKNOWN"

    mr_id = parts[parts.index(ccf_part) + 1] if ccf_part in parts else "UNKNOWN"

    return mr_id, study


def load_dtseries_time_by_grayordinate(fp: Path):
    """
    Load CIFTI dtseries as time × grayordinates.
    HCP dtseries are usually already time × grayordinates.
    """
    img = nib.load(str(fp))
    data = np.asarray(img.dataobj, dtype=np.float32)

    if data.ndim != 2:
        raise ValueError(f"Expected 2D CIFTI data, got shape {data.shape}")

    # Usually dtseries = time × grayordinates.
    # If reversed, transpose.
    if data.shape[0] > data.shape[1]:
        data = data.T

    return data


def compute_dvars(fp: Path):
    mr_id, study = parse_mr_id_and_study(fp)

    try:
        X = load_dtseries_time_by_grayordinate(fp)

        # X shape: T × V
        n_timepoints, n_grayordinates = X.shape

        if n_timepoints < 2:
            raise ValueError(f"Too few timepoints: {n_timepoints}")

        # ----------------------------------------------------
        # Raw DVARS
        # ----------------------------------------------------
        dX = np.diff(X, axis=0).astype(np.float64)
        dvars_framewise = np.sqrt(np.mean(dX ** 2, axis=1))
        dvars_raw = float(np.mean(dvars_framewise))

        # ----------------------------------------------------
        # Standardized DVARS
        # z-score each grayordinate across time, then DVARS
        # ----------------------------------------------------
        mu = np.mean(X, axis=0, dtype=np.float64)
        sd = np.std(X, axis=0, ddof=1, dtype=np.float64)

        good = np.isfinite(sd) & (sd > 0)

        if good.sum() == 0:
            dvars_std = np.nan
        else:
            Z = (X[:, good].astype(np.float64) - mu[good]) / sd[good]
            dZ = np.diff(Z, axis=0)
            dvars_std_framewise = np.sqrt(np.mean(dZ ** 2, axis=1))
            dvars_std = float(np.mean(dvars_std_framewise))

        return {
            "mr_id": mr_id,
            "study": study,
            "n_timepoints": int(n_timepoints),
            "dvars_raw": round(dvars_raw, 6),
            "dvars_std": round(dvars_std, 6),
            "status": "success",
            "error": "",
        }

    except Exception as e:
        return {
            "mr_id": mr_id,
            "study": study,
            "n_timepoints": "",
            "dvars_raw": "",
            "dvars_std": "",
            "status": "failed",
            "error": str(e),
        }


# ============================================================
# Main
# ============================================================

def main():
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)

    files = sorted(Path("/").glob(INPUT_GLOB.lstrip("/")))

    print(f"Found {len(files)} dtseries files")
    print(f"Output: {OUT_CSV}")

    fieldnames = [
        "mr_id",
        "study",
        "n_timepoints",
        "dvars_raw",
        "dvars_std",
        "status",
        "error",
    ]

    with OUT_CSV.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()

        for i, fp in enumerate(files, start=1):
            row = compute_dvars(fp)
            writer.writerow(row)

            if i % 25 == 0 or row["status"] == "failed":
                print(
                    f"[{i}/{len(files)}] "
                    f"{row['status']} | {row['study']} | {row['mr_id']} | "
                    f"n_timepoints={row['n_timepoints']} | "
                    f"dvars_raw={row['dvars_raw']} | dvars_std={row['dvars_std']}"
                )

    print("Saved:", OUT_CSV)


if __name__ == "__main__":
    main()
