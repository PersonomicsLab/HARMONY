#!/usr/bin/env bash
set -euo pipefail

log_dir="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/logs"
job_dir="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/slurm/jobs"

mkdir -p "$log_dir" "$job_dir"

# scripts to submit
declare -A jobs
jobs["rfmri-fslnets-ICA"]="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/idp_extraction/run_fslnets_ICA.py"
jobs["rfmri-fslnets-HCP2016FS"]="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/idp_extraction/run_fslnets_HCP2016FS.py"

for job_name in "${!jobs[@]}"; do

    py_script="${jobs[$job_name]}"
    script_path="${job_dir}/${job_name}.sbatch"

    cat > "$script_path" <<EOF
#!/usr/bin/env bash
#SBATCH -J ${job_name}
#SBATCH -o ${log_dir}/${job_name}.o%j
#SBATCH -e ${log_dir}/${job_name}.e%j
#SBATCH --account=janine_bijsterbosch
#SBATCH --partition=tier2_cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=80G
#SBATCH -t 24:00:00

set -euo pipefail

echo "Running job: ${job_name}"
echo "Running on node: \$(hostname)"
echo "Started at: \$(date)"

source /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/utils/harmony_py/bin/activate
module load fsl

python ${py_script}

echo "Finished at: \$(date)"
EOF

    sbatch "$script_path"

    echo "Submitted job: $job_name"
    echo "SBATCH script: $script_path"
    echo

done
