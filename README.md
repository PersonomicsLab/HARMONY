HARMONY
=======

Overview
--------
This repository contains scripts used for the HARMONY project: a harmonized large-scale neuroimaging resource designed to support research on anxious misery and related mental health phenotypes. The codebase includes scripts for HCP-style preprocessing support, image-derived phenotype (IDP) extraction, quality-control metric extraction, harmonization, predictive modelling, and SLURM-based job submission.

Repository structure
--------------------
scripts/
    Core analysis and processing scripts.

    analysis/
        Predictive modelling scripts, including principal component regression and generalizability analyses.

    harmonization/
        R and shell scripts for ComBat-GAM and CovBat-GAM harmonization.

    hcp_pipeline/
        HCP-style preprocessing support scripts, feature extraction helpers, and supporting atlas/library files.

    idp_extraction/
        Scripts for extracting structural, diffusion, and resting-state fMRI image-derived phenotypes.

    qc_extraction/
        Scripts for extracting imaging quality-control metrics, including JSON conversion checks and rfMRI DVARS.

    utils/
        Utility scripts for file organization, sanity checks, subject-level IDP matrices, and local R package dependencies.

slurm/
    SLURM submission scripts and batch-job templates for running processing, extraction, analysis, and plotting workflows on a high-performance computing cluster.

General workflow
----------------
A typical HARMONY workflow is:

1. Organize or link input imaging data into the expected folder structure.
2. Run HCP-style preprocessing and structural processing as needed.
3. Extract IDPs from structural MRI, diffusion MRI, and resting-state fMRI outputs.
4. Extract QC metrics and run sanity checks on extracted IDPs.
5. Harmonize IDPs across cohorts or acquisition sites using ComBat-GAM or CovBat-GAM.
6. Run downstream predictive modelling and generalizability analyses.
7. Submit large jobs through the SLURM scripts when running on an HPC cluster.

Dependencies
------------
The scripts are written primarily in shell, Python, R, MATLAB, and supporting compiled/library code. Depending on the workflow, expected dependencies may include:

- FSL
- FreeSurfer
- Connectome Workbench
- HCP Pipelines
- MATLAB
- Python 3 with scientific computing packages
- R with harmonization-related packages
- SLURM, for cluster execution

Users should review each script and update hard-coded paths, module-loading commands, environment variables, and input/output directories before running the workflow on a new system.

Notes
-----
This repository is intended to document and support reproducible HARMONY processing and analysis workflows. Some scripts may assume the folder structure, software modules, and file paths used by the original computing environment. Before re-use, users should adapt paths and confirm that required input files are available.
