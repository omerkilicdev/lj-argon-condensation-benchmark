#!/bin/bash
#SBATCH --partition=main
#SBATCH --job-name=gc_lj
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --output=logs/%x_%A_%a.out
# One array element = one line of $TASKS: tag followed by the LAMMPS -var arguments.
# Set LMP to the LAMMPS executable and RUNS to the output directory before submitting:
#   sbatch --export=ALL,TASKS=tasks_lj01.txt,LMP=$HOME/grandc_md_venv/bin/lmp,RUNS=../runs --array=1-N md/job_lj.sh
export OMP_NUM_THREADS=1
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"  # submit from md/
mkdir -p "${RUNS:=../runs}" logs
L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${TASKS:?set TASKS}"); set -- $L
tag=$1; shift
echo "$(hostname) $(date) $tag $@"
rm -f "$RUNS/$tag.vap" "$RUNS/$tag.full"
"${LMP:?set LMP}" -in in.lj -var tag "$RUNS/$tag" "$@" -log "$RUNS/$tag.log" -screen none || { echo "LAMMPS failed"; exit 1; }
echo "done $(date)"
