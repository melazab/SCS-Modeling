#!/usr/bin/env bash
# Rebuild the normal T6-T11 anatomy set from src/extend/anatomy_spec.toml, end to end.
#
#   src/extend/build_normal_set.sh [--from STEP]      # ~25 min on the workstation (20 cores), memory-capped
#
# Steps, in order: map bone aorta canal roots rami assemble conform audit views
# (--from skips the steps before STEP; their outputs must exist).
#
# One-time data steps (their outputs live in src/extend/data/, rerun only if the sources change):
#   pam50_profile.py     PAM50 cord, sac and segment positions (needs a Python with nibabel)
#   histology_shapes.py  cord and gray-matter shapes from Cramer & Darby Fig. 9-6
set -euo pipefail
cd "$(dirname "$0")/../.."
PY=src/extend/.venv/bin/python
G=fem/out/geometry
W=18                                                             # workers (20 cores)
CAP=(systemd-run --user --scope -q -p MemoryMax=26G)
FROM=map
if [ "${1:-}" = "--from" ]; then FROM=$2; fi
STEPS=(map bone aorta canal roots fit rami assemble vessels prune conform audit views)
on=0
run() {   # true once STEP is at or after FROM
  local s
  for s in "${STEPS[@]}"; do
    [ "$s" = "$FROM" ] && on=1
    [ "$s" = "$1" ] && break
  done
  if [ $on = 1 ]; then echo "=== $1 ($(date +%H:%M:%S))"; return 0; fi
  return 1
}

if run map; then
  "${CAP[@]}" $PY src/extend/normal_spine.py --workers $W                    # column; small bodies smooth-mapped -> normal_t6_t11
fi
if run bone; then
  mkdir -p $G/normal_t6_t11_bone
  for v in V1-2 V1-3 V1-4 V1-4__up1 V1-4__up2 V1-4__up3; do                  # fill RADO's empty channels through each body
    systemd-run --user --scope -q -p MemoryMax=4G $PY src/extend/fill_channels.py "$G/normal_t6_t11/T8-10 - $v.STL" "$G/normal_t6_t11_bone/T8-10 - $v.STL" &
  done
  wait
fi
if run aorta; then
  "${CAP[@]}" $PY src/extend/fit_aorta.py                                     # aorta just clear of bodies and discs
fi
if run canal; then
  rm -f $G/normal_t6_t11_canal/*.STL
  "${CAP[@]}" $PY src/extend/build_canal.py --workers $W                     # cord, gray, CSF, dura, epidural, canal vessels
fi
if run roots; then
  rm -rf $G/normal_t6_t11_roots
  "${CAP[@]}" $PY src/extend/build_roots.py --workers $W                     # rootlets, roots; RADO's foramen parts cut at the sac
  "${CAP[@]}" $PY src/extend/fit_covers.py                                    # the left spinal nerves' dural cover RADO left out
fi
if run fit; then
  # v16: empty. v14-v15 grew bone into the epidural cylinder (fit_bone_canal.py; it buried the discs) and filled
  # each foramen with fat around a Cramer funnel sleeve (build_foramen_fat.py; far from RADO's sleeves). RADO's own
  # sleeves, covers and bone are back; nothing is fitted here.
  rm -rf $G/normal_t6_t11_fit
fi
if run rami; then
  "${CAP[@]}" $PY src/extend/fit_rami.py                                      # sympathetic rami end at their spinal nerve
  "${CAP[@]}" $PY src/extend/build_trunk.py                                   # one smooth sympathetic trunk per side
fi
if run assemble; then
  $PY src/extend/assemble_set.py                                              # -> normal_t6_t11_assembled (symlinks)
  "${CAP[@]}" $PY src/extend/mirror_set.py                                    # strict right -> left bilateral symmetry about x = x0
fi
if run vessels; then
  "${CAP[@]}" $PY src/extend/fit_sleeves.py                                   # RADO's dural sleeves stay out of the discs
  "${CAP[@]}" $PY src/extend/fit_nerves.py                                    # root branches end inside the nerve they join
fi
if run prune; then
  # v16c: no vasculature (assemble_set.py VESSELS = False); prune_vessels, build_radicular and connect_vessels are not run
  "${CAP[@]}" $PY src/extend/trim_ends.py prepare $G/normal_t6_t11_assembled  # bodies past shared end planes (no coplanar caps)
  "${CAP[@]}" $PY src/extend/root_csf.py --set $G/normal_t6_t11_assembled --rado STL_files
fi
if run conform; then
  # The root junction blend peaks at ~85 GB after the splice, past this cap: v16e ran this step's commands on a
  # cluster node (24 cores, 140 GB, 26 min).
  rm -rf $G/normal_t6_t11_conformal
  "${CAP[@]}" $PY src/extend/conform.py --src $G/normal_t6_t11_assembled --out $G/normal_t6_t11_conformal --workers $W \
      --priority grey,white,drg,root,sympathetic,blood,csf,dura,epidural,disc,vertebra --min-piece 0.2 --split root \
      --junction-blend root:DorsolBranch:DorsalRoots                            # smooth where ventral roots join the spinal nerves
  "${CAP[@]}" $PY src/extend/trim_ends.py trim $G/normal_t6_t11_conformal $G/normal_t6_t11_assembled/trim_ends.json  # one cut per end plane
  $PY src/extend/depinch_set.py $G/normal_t6_t11_conformal                     # zero-volume fins and pinch edges conform left
  cp $G/normal_t6_t11_assembled/centreline.json $G/normal_t6_t11_assembled/manifest.json $G/normal_t6_t11_conformal/
  $PY src/extend/label_set.py $G/normal_t6_t11_conformal                       # the model's own level names
fi
if run audit; then
  "${CAP[@]}" $PY src/extend/audit_set.py $G/normal_t6_t11_conformal --workers $W --no-pockets
  $PY src/extend/render_spec.py
fi
if run views; then
  # layer-by-layer views to inspect before anything else (studies/normal_spine/layers/)
  mkdir -p studies/normal_spine/layers
  for L in "vertebra,disc:L1_bone_discs" "disc:L1_discs_only" "vertebra,disc,blood:L2_vessels" "epidural,dura,csf:L3_canal" \
           "white,grey:L4_cord" "white,grey,root,drg:L5_roots" "vertebra,blood,sympathetic:L6_sympathetic"; do
    "${CAP[@]}" $PY src/extend/layer_views.py $G/normal_t6_t11_conformal studies/normal_spine/layers/${L#*:}.png --tissues ${L%%:*}
  done
  "${CAP[@]}" $PY src/extend/closeup_views.py $G/normal_t6_t11_conformal studies/normal_spine/layers/closeups_a.png --spot drez --spot drez_cut --spot top
  "${CAP[@]}" $PY src/extend/closeup_views.py $G/normal_t6_t11_conformal studies/normal_spine/layers/closeups_b.png --spot rami --spot disc_back --spot bodies
  "${CAP[@]}" $PY studies/normal_spine/quality/neuro_views.py $G/normal_t6_t11_conformal studies/normal_spine/layers/neuro
fi
echo "=== done ($(date +%H:%M:%S))"
