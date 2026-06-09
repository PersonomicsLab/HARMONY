#!/usr/bin/env bash
#SBATCH -J plot_fslnets_lambda_v2
#SBATCH -o /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs/plot_fslnets_lambda_v2.o%j
#SBATCH -e /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs/plot_fslnets_lambda_v2.e%j
#SBATCH --account=janine_bijsterbosch
#SBATCH --partition=tier2_cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=100G
#SBATCH -t 4:00:00

set -euo pipefail

source /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/utils/harmony_py/bin/activate

python /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/idp_extraction/plot_fslnets_regularization-partial.py
