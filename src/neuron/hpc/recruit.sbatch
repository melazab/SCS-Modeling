#!/bin/bash
#SBATCH -J scs-recruit
#SBATCH -A tlv
#SBATCH -N 1
#SBATCH -o %x-%j.log
# Usage: sbatch -n <tasks> --mem=<size> --time=<limit> recruit.sbatch <run_dir> <out_dir> [plan options]
#        SCS_STOP_AFTER=sample stops after sampling: the label check (which fibers
#        cross another tissue's elements), no thresholds.
# Fibre recruitment for one solved lead (src/neuron/recruitment.py): plan in
# the NEURON venv, sample the solution once in the fem venv, one threshold per
# task, then the report. A rerun resumes: the plan and the samples are kept,
# finished thresholds are skipped.
set -euo pipefail
RUN=$(readlink -f "$1"); OUT=$(readlink -m "$2"); shift 2
source "$HOME/scs/SCS-Modeling/fem/hpc/scs-env.sh"
NRN="$HOME/scs/neuron-venv/bin/python"
# sbatch copies the submitting shell's DISPLAY (ssh X11 forwarding), and
# NEURON then dies on the node with "can't open DISPLAY".
unset DISPLAY
export NEURON_MODULE_OPTIONS=-nogui
cd "$SCS_ROOT/src/neuron"
echo "== $(date) node $(hostname) tasks ${SLURM_NTASKS:-1} run $RUN out $OUT"
echo "== plan $(date)"
[ -f "$OUT/plan.json" ] || "$NRN" -u recruitment.py plan "$RUN" "$OUT" "$@"
# The plan names the solution (solution_bg.npz unless told otherwise).
SOLUTION=$("$NRN" -c 'import json, sys; print(json.load(open(sys.argv[1]))["solution"])' "$OUT/plan.json")
echo "== sample $(date) $SOLUTION"
[ -f "$OUT/sampled.ok" ] || { "$SCS_PY" -u sample_fem.py "$SOLUTION" --batch "$OUT/sample_batch.json"; touch "$OUT/sampled.ok"; }
FAILED=$(find "$OUT/samples" -name '*.error.json' | wc -l)
echo "== label check: $(find "$OUT/samples" -name '*.npz' | wc -l) sampled, $FAILED failed"
find "$OUT/samples" -name '*.error.json' -printf '   %f\n' | sort | head -50
if [ "${SCS_STOP_AFTER:-}" = sample ]; then echo "== DONE (stopped after sampling) $(date)"; exit 0; fi
echo "== thresholds $(date)"
"$NRN" -u recruitment.py run "$OUT" --jobs "${SLURM_NTASKS:-1}"
echo "== report $(date)"
"$NRN" -u recruitment.py report "$OUT"
echo "== DONE $(date)"
