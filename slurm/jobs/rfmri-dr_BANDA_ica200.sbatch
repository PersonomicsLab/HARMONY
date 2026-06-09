#!/usr/bin/env bash
#SBATCH -J rfmri-dr_BANDA_ica200
#SBATCH -o /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs/rfmri-dr_BANDA_ica200.o%j
#SBATCH -e /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs/rfmri-dr_BANDA_ica200.e%j
#SBATCH --account=janine_bijsterbosch
#SBATCH --partition=tier2_cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=60G
#SBATCH -t 12:00:00

set -euo pipefail

source /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/utils/harmony_py/bin/activate
bash  /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/run_dual_regression.sh BANDA 200
