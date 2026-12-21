#!/bin/bash
#SBATCH -J field-views
#SBATCH -A tlv
#SBATCH -N 1
#SBATCH -o %x-%j.log
# Usage: sbatch -p smp -n 2 --mem=84G field_views.sbatch <run_dir> <out_dir> <weights, e.g. 3:1,5:-1> [field_views.py options]
# Smooth field quantities (V, |E|, E along the cord, d2V/ds2) on axial,
# sagittal, coronal and cord-surface views of the run's surround solution
# (fem/scripts/field_views.py). Peak memory is the solution's mesh (~30-50 GB
# at 66 M nodes); a few minutes.
set -euo pipefail
RUN=$(readlink -f "$1"); OUT=$(readlink -m "$2"); W=$3; shift 3
source "$HOME/scs/SCS-Modeling/fem/hpc/scs-env.sh"
cd "$SCS_ROOT/fem/scripts"
echo "== $(date) node $(hostname) run $RUN out $OUT weights $W $*"
"$SCS_PY" -u field_views.py "$RUN" --background --weights "$W" --out "$OUT" "$@"
echo "== DONE $(date)"
