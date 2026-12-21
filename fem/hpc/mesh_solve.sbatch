#!/bin/bash
#SBATCH -J scs-mesh-solve
#SBATCH -A tlv
#SBATCH -N 1
#SBATCH -o %x-%j.log
# Usage: sbatch -n <tasks> --mem=<size> --time=<limit> mesh_solve.sbatch <run_dir> [mesh|solve|both|basis|section] [background|nobackground]
# basis rebuilds only the surface basis from a solution already here (no solve).
# section cuts the solution with the planes in <run_dir>/sections/request.json
# (field_section.py: the Cross-section viewer's Field on cut).
# <run_dir> holds params.json and lead/. The solve includes the background
# tissue (solution_bg.npz) unless told nobackground (solution.npz). One MPI
# task per core; meshing uses the same cores as threads. The solve budget is
# 85% of the SLURM allocation, never the node's free RAM (other jobs share it).
set -euo pipefail
RUN=$(readlink -f "$1"); STAGE=${2:-both}; BG=${3:-background}
case $BG in background) BG_FLAG=--background ;; nobackground) BG_FLAG= ;; *) echo "bad background option: $BG"; exit 2 ;; esac
source "$HOME/scs/SCS-Modeling/fem/hpc/scs-env.sh"
NP=${SLURM_NTASKS:-1}
MEM_GB=$(( ${SLURM_MEM_PER_NODE:-8192} * 85 / 100 / 1024 ))
echo "== $(date) node $(hostname) tasks $NP solve budget ${MEM_GB} GB stage $STAGE run $RUN"
cd "$SCS_ROOT/fem/scripts"
# Each "PROGRESS <pct>" gets a "PROGRESS_AT <pct> <epoch>" line just before it,
# from this node's clock, so FreeCAD can time a stage that began while it was
# closed or offline (scs_stages.StageClock.began). Older panels ignore the line.
stamp() { awk '/^PROGRESS [0-9]+$/ { print "PROGRESS_AT " $2 " " systime() } { print; fflush() }'; }
if [[ $STAGE == mesh || $STAGE == both ]]; then
  echo "== mesh $(date)"
  OMP_NUM_THREADS=$NP "$SCS_PY" -u mesh_preview.py "$RUN" "$RUN/params.json" | stamp
fi
if [[ $STAGE == solve || $STAGE == both ]]; then
  echo "== solve $(date)"
  # Elmer's case and per-partition results (110-160 GB a run) live on group
  # scratch (2 T): the tlv /home quota is 300 G HARD and a full one killed a
  # save. Scratch is purged 14 days after the last change, so archive what is
  # worth keeping with rclone move to box:lead_runs/<run>/. A run that already
  # has a real elmer directory here (resuming) keeps it.
  ELMER_DIR="$RUN/elmer${BG_FLAG:+_bg}"
  if [[ ! -d $ELMER_DIR ]]; then
    SCRATCH_DIR="/scratch/pioneer/users/$USER/scs/$(basename "$RUN")/$(basename "$ELMER_DIR")"
    mkdir -p "$SCRATCH_DIR"
    ln -sfn "$SCRATCH_DIR" "$ELMER_DIR"
    echo "== Elmer files in $SCRATCH_DIR"
  fi
  # solve_cases.json (fem/scripts/case_basis.py) asks for one field per listed
  # current pattern, e.g. a 3+/5- bipole on each lead, instead of one per contact.
  SOLVER=solve_lead.py
  [[ -f $RUN/solve_cases.json ]] && SOLVER=solve_cases.py && echo "== cases: $(cat "$RUN/solve_cases.json")"
  "$SCS_PY" -u $SOLVER "$RUN" --lead-dir "$RUN/lead" $BG_FLAG --cpus "$NP" --memory-gb "$MEM_GB" \
    | stamp | tee "$RUN/solve_lead.log"
  # The same solve_report.json the Potential Visualizer writes after a local solve.
  sed -n 's/^SOLVE_JSON //p' "$RUN/solve_lead.log" > "$RUN/solve_report.json"
fi
if [[ $STAGE == section ]]; then
  echo "== field section $(date)"
  "$SCS_PY" -u field_section.py "$RUN" $BG_FLAG --request "$RUN/sections/request.json" | stamp
fi
if [[ $STAGE == solve || $STAGE == both || $STAGE == basis ]]; then
  # The solution stays here (~12 GB at T6-T12 resolution); FreeCAD plots any
  # montage from each contact's (or case's) potential at the drawn surfaces.
  echo "== surface basis $(date)"
  echo "PROGRESS 97" | stamp      # its own stage in the panels (scs_stages.SOLVE_STAGES)
  "$SCS_PY" -u surface_basis.py "$RUN" $BG_FLAG
fi
echo "== DONE $(date)"
