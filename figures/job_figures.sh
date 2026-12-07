#!/bin/bash
#SBATCH --partition=main
#SBATCH --job-name=gc_ljviz
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=figures/%x_%j.out
# README figures. Submit from the repository root:
#   sbatch --export=ALL,LMP=/path/to/lmp,PY=/path/to/python figures/job_figures.sh
# PY needs numpy, matplotlib and the ovito module (pip install ovito matplotlib).
# Figure 1 needs one short visualisation run (T* = 0.851, 1 kT deposits, ~4 min on one core); figure 2 is drawn
# from results/data/lj01.json only. The snapshot is kept in figures/snapshot/ so figure 1 can be redrawn without LAMMPS.
set -euo pipefail
export OMP_NUM_THREADS=1
mkdir -p figures/snapshot
tag=viz_T851_e1
if [ ! -s figures/snapshot/$tag.snap ]; then
  ( cd md && "${LMP:?set LMP}" -in in.lj_snapshot -var T 0.851 -var seed 99001 -var steps 12000 -var mode 1 \
      -var en 1.0 -var every 1200 -var fulld 0 -var tag ../figures/snapshot/$tag \
      -log ../figures/snapshot/$tag.log -screen none )
  grep '^GEOM' figures/snapshot/$tag.log > figures/snapshot/$tag.geom
  rm -f figures/snapshot/$tag.vap
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
"${PY:?set PY}" figures/render_setup.py figures/snapshot/$tag figures/setup.png
"$PY" figures/plot_alpha.py results/data/lj01.json figures/alpha_vs_T.png
