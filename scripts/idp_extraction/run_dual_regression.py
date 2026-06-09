#!/usr/bin/env python3

import argparse
import numpy as np
import pandas as pd
import nibabel as nib
from scipy import signal


def load_cifti_data(path):
    img = nib.load(path)
    data = np.asarray(img.get_fdata(dtype=np.float32))
    return img, data


def demean_rows(x):
    """
    Demean each row across columns.
    For func data shaped T x V, this removes each timepoint's spatial mean.
    Usually not needed, so not used by default.
    """
    return x - np.nanmean(x, axis=1, keepdims=True)


def demean_columns(x):
    """
    Demean each column across rows.
    For func data shaped T x V, this removes temporal mean per grayordinate.
    """
    return x - np.nanmean(x, axis=0, keepdims=True)


def zscore_columns(x, eps=1e-8):
    """
    Z-score each column across rows.
    For func data shaped T x V, this standardizes each grayordinate time series.
    """
    mu = np.nanmean(x, axis=0, keepdims=True)
    sd = np.nanstd(x, axis=0, keepdims=True)
    sd[sd < eps] = 1.0
    return (x - mu) / sd


def compute_power_spectra(timecourses, tr=None):
    """
    Compute simple power spectra for timecourses.
    Input: T x K
    Output DataFrame with frequency + one column per component.
    """
    if tr is None:
        fs = 1.0
    else:
        fs = 1.0 / float(tr)

    freqs, psd = signal.welch(
        timecourses,
        fs=fs,
        axis=0,
        nperseg=min(256, timecourses.shape[0])
    )

    df = pd.DataFrame(psd, columns=[f"IC{i+1}" for i in range(timecourses.shape[1])])
    df.insert(0, "frequency", freqs)
    return df


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "-func",
        required=True,
        help="Path to subject functional CIFTI dtseries file."
    )
    parser.add_argument(
        "-map",
        required=True,
        help="Output path for subject-specific spatial maps, CIFTI dscalar."
    )
    parser.add_argument(
        "-timecourse",
        required=True,
        help="Output CSV path for extracted dual-regression timecourses."
    )
    parser.add_argument(
        "-grp_map",
        required=True,
        help="Path to group-level CIFTI dscalar spatial maps."
    )

    parser.add_argument(
        "--amplitude",
        default=None,
        help="Optional CSV output path for amplitude of extracted timecourses."
    )
    parser.add_argument(
        "--spectra",
        default=None,
        help="Optional CSV output path for power spectra of extracted timecourses."
    )
    parser.add_argument(
        "--func_smooth",
        default=None,
        help="Optional smoothed functional CIFTI dtseries for stage 2 map estimation."
    )
    parser.add_argument(
        "--tr",
        default=None,
        type=float,
        help="Optional TR in seconds, used only for spectra frequency scale."
    )
    parser.add_argument(
        "--standardize_func",
        action="store_true",
        help="Z-score each grayordinate time series before regression."
    )
    parser.add_argument(
        "--no_demean_func",
        action="store_true",
        help="Do not demean functional data across time. Default is to demean."
    )

    args = parser.parse_args()

    # ------------------------------------------------------------
    # Load data
    # ------------------------------------------------------------
    func_img, func_data = load_cifti_data(args.func)
    grp_img, grp_maps = load_cifti_data(args.grp_map)

    # Expected shapes:
    # func_data: T x V
    # grp_maps:  K x V
    if func_data.ndim != 2:
        raise ValueError(f"Functional data should be 2D T x V, got shape {func_data.shape}")

    if grp_maps.ndim != 2:
        raise ValueError(f"Group maps should be 2D K x V, got shape {grp_maps.shape}")

    if func_data.shape[1] != grp_maps.shape[1]:
        raise ValueError(
            "Grayordinate dimension mismatch:\n"
            f"  func has {func_data.shape[1]} grayordinates\n"
            f"  group map has {grp_maps.shape[1]} grayordinates"
        )

    # Replace non-finite values
    func_data = np.nan_to_num(func_data, nan=0.0, posinf=0.0, neginf=0.0)
    grp_maps = np.nan_to_num(grp_maps, nan=0.0, posinf=0.0, neginf=0.0)

    # ------------------------------------------------------------
    # Minimal preprocessing
    # ------------------------------------------------------------
    if not args.no_demean_func:
        func_data = demean_columns(func_data)

    if args.standardize_func:
        func_data = zscore_columns(func_data)

    # ------------------------------------------------------------
    # Dual regression stage 1
    #
    # Given:
    #   Y = subject data, shape T x V
    #   S = group spatial maps, shape K x V
    #
    # Estimate:
    #   TC = Y @ pinv(S), shape T x K
    # ------------------------------------------------------------
    print("Stage 1: extracting timecourses")

    grp_pinv = np.linalg.pinv(grp_maps)
    timecourses = func_data @ grp_pinv

    tc_cols = [f"IC{i+1}" for i in range(timecourses.shape[1])]
    pd.DataFrame(timecourses, columns=tc_cols).to_csv(args.timecourse, index=False)

    # ------------------------------------------------------------
    # Optional amplitude
    # Here amplitude is SD of each extracted component timecourse.
    # ------------------------------------------------------------
    if args.amplitude is not None:
        amp = np.std(timecourses, axis=0, ddof=1)
        amp_df = pd.DataFrame({
            "component": tc_cols,
            "amplitude_sd": amp
        })
        amp_df.to_csv(args.amplitude, index=False)

    # ------------------------------------------------------------
    # Optional spectra
    # ------------------------------------------------------------
    if args.spectra is not None:
        spectra_df = compute_power_spectra(timecourses, tr=args.tr)
        spectra_df.to_csv(args.spectra, index=False)

    # ------------------------------------------------------------
    # Dual regression stage 2
    #
    # Estimate subject-specific maps:
    #   beta = pinv(TC) @ Y
    #
    # If func_smooth is provided, use smoothed data for stage 2.
    # This mirrors common dual-regression practice.
    # ------------------------------------------------------------
    print("Stage 2: estimating subject-specific spatial maps")

    if args.func_smooth is not None:
        smooth_img, stage2_data = load_cifti_data(args.func_smooth)

        if stage2_data.shape != func_data.shape:
            raise ValueError(
                "func_smooth shape does not match func shape:\n"
                f"  func:        {func_data.shape}\n"
                f"  func_smooth: {stage2_data.shape}"
            )

        stage2_data = np.nan_to_num(stage2_data, nan=0.0, posinf=0.0, neginf=0.0)

        if not args.no_demean_func:
            stage2_data = demean_columns(stage2_data)

        if args.standardize_func:
            stage2_data = zscore_columns(stage2_data)
    else:
        stage2_data = func_data

    tc_pinv = np.linalg.pinv(timecourses)
    subject_maps = tc_pinv @ stage2_data

    subject_maps = subject_maps.astype(np.float32)

    # ------------------------------------------------------------
    # Save output CIFTI dscalar
    #
    # Reuse group map header axes:
    #   axis 0 = scalar/component axis
    #   axis 1 = brain model axis
    # ------------------------------------------------------------
    try:
        scalar_axis = grp_img.header.get_axis(0)
        brain_axis = grp_img.header.get_axis(1)
        new_header = nib.cifti2.Cifti2Header.from_axes((scalar_axis, brain_axis))
    except Exception:
        # Fallback: create generic scalar names if axis extraction fails
        scalar_axis = nib.cifti2.cifti2_axes.ScalarAxis(tc_cols)
        brain_axis = func_img.header.get_axis(1)
        new_header = nib.cifti2.Cifti2Header.from_axes((scalar_axis, brain_axis))

    out_img = nib.Cifti2Image(subject_maps, header=new_header, nifti_header=grp_img.nifti_header)
    nib.save(out_img, args.map)

    print("Done")
    print(f"Saved map:        {args.map}")
    print(f"Saved timecourse: {args.timecourse}")


if __name__ == "__main__":
    main()
