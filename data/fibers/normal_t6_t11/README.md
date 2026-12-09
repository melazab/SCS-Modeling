# Fibers on the normal T6-T11 model

Axon trajectories for `NBF_RADO-SCS_model.FCStd`, one JSON file per fiber,
coordinates in mm in the model's frame. The model's `Fibers` group shows
these as simplified polylines; the points here are the full-resolution ones.

| folder   | fibers | made by                                  |
| -------- | ------ | ---------------------------------------- |
| `cord/`  | 40 dorsal column (`dc_*`), 40 lateral spinothalamic (`st_*`) | `src/atlas/place_fibers.py` |
| `roots/` | 168 dorsal root (`dr_*`), 167 ventral root (`vr_*`), T6-T11 | `src/atlas/place_rootlet_fibers.py` |

Root fibers run two per rootlet, seven rootlets per root, from the dorsal or
ventral horn along the rootlet into the root and out to the DRG (dorsal) or
the spinal nerve (ventral). Their points start at the gray-matter end.

Each file has `name`, `tract`, `side`, `points`, `units` and
`allowed_tissues` (the tissues the fiber may cross; every fiber was checked
against them), plus tract-specific metadata. `fibers.json` and
`root_fibers.json` index each folder. No fiber has been anatomically
reviewed yet (`anatomically_validated: false`).
