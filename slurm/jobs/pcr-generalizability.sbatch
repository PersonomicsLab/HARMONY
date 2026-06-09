#!/usr/bin/env bash
#SBATCH -J pcr-generalizability
#SBATCH -o /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs/pcr-generalizability.o%j
#SBATCH -e /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs/pcr-generalizability.e%j
#SBATCH --account=janine_bijsterbosch
#SBATCH --partition=tier2_cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=200G
#SBATCH -t 60:00:00
#SBATCH --exclude=highmem01

set -euo pipefail

source /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/utils/harmony_py/bin/activate

python /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/analysis/pcr_generalizability.py
