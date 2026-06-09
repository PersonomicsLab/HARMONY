#!/usr/bin/env bash
#SBATCH -J rfmri-HCP2016FS_HARMONY
#SBATCH -o /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs/rfmri-HCP2016FS_HARMONY.o%j
#SBATCH -e /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs/rfmri-HCP2016FS_HARMONY.e%j
#SBATCH --account=janine_bijsterbosch
#SBATCH --partition=tier2_cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=40G
#SBATCH -t 24:00:00

set -euo pipefail

bash /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/idp_extraction/run_rfmri-ts_HCP2016FS.sh
