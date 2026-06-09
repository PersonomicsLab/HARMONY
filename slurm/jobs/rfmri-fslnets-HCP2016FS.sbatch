#!/usr/bin/env bash
#SBATCH -J rfmri-fslnets-HCP2016FS
#SBATCH -o /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs/rfmri-fslnets-HCP2016FS.o%j
#SBATCH -e /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs/rfmri-fslnets-HCP2016FS.e%j
#SBATCH --account=janine_bijsterbosch
#SBATCH --partition=tier2_cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=80G
#SBATCH -t 24:00:00

set -euo pipefail

echo "Running job: rfmri-fslnets-HCP2016FS"
echo "Running on node: $(hostname)"
echo "Started at: $(date)"

source /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/utils/harmony_py/bin/activate
module load fsl

python /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/idp_extraction/run_fslnets_HCP2016FS.py

echo "Finished at: $(date)"
