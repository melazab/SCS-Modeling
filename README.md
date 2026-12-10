# Computational modeling of dorsal and ventral spinal cord stimulation

A forward model of spinal cord stimulation (SCS) assembled from open tools:
anatomy in FreeCAD, meshing in Gmsh, quasi-static current conduction in Elmer,
multicompartment axons in NEURON. What a run produces is a threshold: the
current at which a given fiber in a given position starts to fire.

## Why ventral stimulation

SCS has targeted the dorsal columns almost exclusively since 1967. Its mechanism
is still contested, and real-world effectiveness is near 40%. A small clinical
literature, including a case series from our group [4], reports that *ventral*
lead placement helps some patients more, and there is no accepted explanation.

The leading hypothesis is that dorsal stimulation reaches the spinothalamic pain
pathways only transsynaptically, while ventral stimulation reaches them
directly. Recordings alone cannot settle this: a signal on a distant lead may be
a relay, or it may be current spreading through cerebrospinal fluid. The model
has no synapses, so it computes what volume conduction and direct axonal
excitation explain on their own. Where it predicts no activation and a recording
shows one, a relay is present.

## Status

- **Model.** [`NBF_RADO-SCS_model.FCStd`](NBF_RADO-SCS_model.FCStd) (FreeCAD 1.0
  or later) is a normal adult thoracic spine, T6–T11, rebuilt from RADO-SCS 3.0:
  67 conformal bodies and 415 axon trajectories. The document declares its
  geometry set in its metadata (`SCS_GEOMETRY = normal_t6_t11_conformal`), so
  FreeCAD opens on the matching anatomy.
- **Mesh.** 257,354,199 tetrahedra on 41,248,734 nodes for the three-lead model:
  193.6 M of tissue and 63.7 M of background. Built on a cluster.
- **Fields.** Solved on that mesh on 2026-11-30: two bipolar cases, 24 MPI ranks,
  2.6 h, 210 GB peak, relative residuals below 10⁻⁷. Tissue labels were resolved
  per element, with white matter anisotropic in 60 direction bins.
- **Activation.** Recruitment against these fields is newer than the results
  below and is not reported here yet.
- **The results and checks below** are all from the previous geometry, the
  extended T6–T12 model, which is what the pipeline was validated on.

## The model

RADO's vertebral levels are copies of one level unit: 224 of its 232 per-level
bodies are exact rigid copies of a sibling. That is what allows a normal column
to be built from RADO's own parts instead of from a new CAD model. The bodies are
straightened, re-slabbed to CT heights (Busscher et al., Table 3) and re-bent
into 25° of kyphosis over T2–T12, carried by wedge angles that peak at T7 and
never exceed 5° (Cramer & Darby pp. 211–212). RADO's three vertebrae become
T9–T11 in the paper's naming; the three levels above them are its own top-step
copies, re-fitted the same way.

The canal is rebuilt rather than inherited. White and gray matter follow the
textbook thoracic cord drawing (Cramer Fig. 9-4, segment T6) at PAM50 size. CSF,
dura and epidural space are fitted around them from PAM50 and from dorsal-CSF
measurements in SCS candidates. Each dorsal and each ventral root carries seven
rootlets, with the DRG and the sympathetic chain. Every dimension, its source and
whether it is decided or still provisional is in
[`src/extend/anatomy_spec.toml`](src/extend/anatomy_spec.toml).

Adjacent bodies share their interfaces exactly and no two overlap beyond the
audit's 0.0015 mm³ tolerance, so the set meshes as it stands without a repair
step. There is no vasculature in this version; each vessel's space goes to the
tissue it ran through.

![The conformal T6-T11 model with its fiber trajectories](docs/figures/model_t6_t11.png)

### Fibers

415 trajectories in the model's `Fibers` group. 40 dorsal column and
40 lateral spinothalamic fibers sit in PAM50 tract maps registered to the cord at
every level ([`src/atlas/`](src/atlas/)); 335 root fibers (168 dorsal, 167
ventral, T6–T11, two per rootlet) run from the horn along the rootlet into the
root and out to the DRG or the spinal nerve
([`src/atlas/place_rootlet_fibers.py`](src/atlas/place_rootlet_fibers.py)).
The full-resolution points are in
[`data/fibers/normal_t6_t11/`](data/fibers/normal_t6_t11/). Every fiber is
checked against the tissues it is allowed to cross; none has been reviewed by an
anatomist yet (`anatomically_validated: false` in every file).

## The pipeline

```mermaid
flowchart LR
    A["<b>Geometry</b><br/>FreeCAD<br/><i>conformal T6–T11 anatomy<br/>parametric leads</i>"]
    B["<b>Mesh</b><br/>Gmsh<br/><i>257 M tetrahedra<br/>tissue label per element</i>"]
    C["<b>Field</b><br/>Elmer<br/><i>∇·(σ∇V)=0<br/>basis fields at 1 A</i>"]
    D["<b>Activation</b><br/>NEURON<br/><i>MRG axons<br/>thresholds</i>"]
    A --> B --> C --> D
```

Each stage is defined by the artifact it produces, not by the tool that produces
it: labeled geometry, a mesh with one tissue label per element, basis fields,
thresholds. Every artifact carries a manifest and a content signature, and every
stage refuses a stale or partial input instead of consuming it quietly. That is
what lets a tool be replaced.

The field is solved as a set of basis fields at 1 A each: either one per contact,
with the return current spread over the insulated outer boundary, or one per
chosen case, such as a bipole (the T6–T11 runs use two). Any montage the basis
spans is then a linear combination, `V = Σᵢ aᵢ φᵢ`. Changing which contacts are driven, or by how much,
costs a weighted sum; only a change in geometry costs another solve. This is what
makes an interactive field viewer practical on top of a 2.6-hour solve.

## Results: the previous geometry

These runs come from the extended T6–T12 model, meshed as a box and classified
element by element, before the T6–T11 model above existed. Two placements, one
montage: 10 mA per contact, 20 mA total, 220 µs per phase at 90 Hz, each lead
modeled at the level it would clinically occupy.

|                                        | dorsal lead, T12                  | ventral lead, T10      |
| -------------------------------------- | --------------------------------- | ---------------------- |
| mesh                                   | 2,855,592 nodes / 17,334,566 tets | 2,853,475 / 17,322,431 |
| solve, 14 MPI ranks                    | 2.64 h                            | 2.52 h                 |
| contact to cord surface                | 3.53 mm                           | 2.56 mm                |
| contact to nearest dorsal-column fiber | 4.9 mm                            | 7.6 mm                 |
| Aβ threshold, 0.5 mm deep              | 12.5 – 13.1 mA                    | 72.2 – 75.3 mA         |
| Aβ threshold, 1.2 mm deep              | 19.3 – 19.8 mA                    | 43.8 – 44.0 mA         |

Ranges span the two lateral offsets; the fiber is a 5.7 µm Aβ axon of the
dorsal column.

The dorsal lead is the more efficient of the two at both depths, by 5.8× at
0.5 mm and 2.2× at 1.2 mm. The ratio matters more than the ranking, because it
reverses with depth: a deeper fiber is farther from a dorsal contact and closer
to a ventral one, so the dorsal advantage falls by a factor of 2.6. That
direction follows from the geometry alone, and the simulation reproduces it at
both lateral offsets.

One of those numbers is weaker than the rest. The 0.5 mm dorsal threshold
(12.5 mA) came from an activating function that peaked on a single element of
the 17 M mesh; re-meshing the same lead at 52 M moved the activating function by
19–38 % rms near its peak, while compartment potentials moved by less than 3 %.
The 5.8× end of the ratio rests on that threshold and is being redone. The
1.2 mm pair does not have this problem. The runs are also historical in a second
sense: the NEURON sampling code has changed since they were made, so they no
longer pass its provenance check.

![Axial potential field, dorsal vs ventral lead](docs/figures/field_dorsal_vs_ventral.png)

Axial sections through the driven contacts of each lead, same montage, one column
per waveform phase. DC, LST and AST mark the dorsal column and the lateral and
anterior spinothalamic tracts as anatomical landmarks; they are not separate
model compartments. Color is clipped at ±0.35 V, the white-matter range, against
a true peak of 7.26 V, so the epidural space saturates.

One commonly assumed mechanism did not hold in that canal. The cord sat nearly
centered in the thecal sac, 2.80 mm of CSF dorsally against 2.63 mm ventrally, so
the textbook thicker-dorsal-CSF asymmetry was absent. What separated the two
placements was which part of the cord each contact faces. The T6–T11 canal has
its own CSF profile, measured per level, and does not inherit this one.

## Verification

| check                                                       | result                                                                              | scope                            |
| ----------------------------------------------------------- | ----------------------------------------------------------------------------------- | -------------------------------- |
| Elmer (MUMPS) against the Python P1 assembly, same mesh     | 9.1×10⁻³ V maximum difference over a 2667.6 V range (0.0003 %)                      | one mesh, one montage            |
| Floating contacts                                           | net current and equipotentiality measured per solve, not assumed                    | every solve                      |
| Gauge pin                                                   | reaction current reported as a fraction of 1 A, confirming it carries none          | every solve                      |
| Peak \|E\| in white matter against Khadka et al. 2020 [1]   | 11.51 kV/m (p99.9) against 12 kV/m                                                  | an earlier six-compartment model |

The last row is deliberately narrow in scope. In the same comparison gray matter
came out 1.9× high, which is the direction isotropic white matter predicts:
without a longitudinal shunt, more current crosses into the gray horns instead of
running along the columns. That disagreement is real and unresolved; white matter
has been anisotropic since the extended-model runs, and the gray-matter number has
not been explained.

## What is approximate

- White matter is anisotropic at 0.083 S/m across the fibers and 0.6 S/m along
  the cord, Khadka's anisotropic option, with the fiber direction per element
  taken from the cord centerline tangent. Runs before 2026-10-15 used isotropic
  0.1432 S/m (Khadka's isotropic option) and their numbers are not comparable
  with later ones.
- In the runs above, tissue interfaces are resolved to element size rather than
  followed. The RADO STLs are not tessellated compatibly along shared
  boundaries, so no conformal mesh can be stitched from them; the runs use a box
  mesh with point-in-shell classification. The T6–T11 mesh is built the same
  way: its STLs share their interfaces exactly, but the mesh does not follow
  them, so its interfaces are also resolved to element size (about 0.15 mm in
  the roots).
- No mesh convergence study exists for the two models above; there is one
  threefold re-mesh of a single lead (17 M to 52 M), quoted above. The T6–T11
  mesh uses 257 M tetrahedra without a convergence study of its own.
- Fiber trajectories are checked against the tissues they may cross, but not
  reviewed anatomically.
- One healthy anatomy, a fixed cord, no peri-electrode scar and no
  electrode–tissue interface model. Thresholds here compare montages; they are not
  predictions for a patient.

Longer list, with evidence: [`fem/README.md`](fem/README.md).

## Running it

```bash
python3 -m venv fem/.venv
fem/.venv/bin/pip install -r fem/requirements.txt
fem/.venv/bin/python fem/scripts/verify_solver.py   # analytic sphere; must pass first

SCS_GEOMETRY=rado bash fem/run_all.sh   # RADO's own T10-T12 STLs, shipped in STL_files/
```

One FreeCAD session works on one anatomy set, chosen by `SCS_GEOMETRY`:
`rado` (RADO's own STLs), `rado_up4_conformal` (the extended model) or
`normal_t6_t11_conformal` (the model above). The generated sets live under
`fem/out/geometry/`, which is not tracked, so a fresh clone can only run `rado`.
The T6–T11 set is built by `src/extend/build_normal_set.sh`
([`src/extend/README.md`](src/extend/README.md)); its conform step peaks at about
85 GB of memory and runs on a cluster.

Elmer needs `ELMER_HOME` and `ELMER_SOLVER_HOME` set, not just its `bin/` on
`PATH`. Without `ELMER_SOLVER_HOME`, `ElmerSolver` fails with
`elements.def not found`.

The FreeCAD panels are macros in [`fem/scripts/`](fem/scripts/) and
[`src/freecad/`](src/freecad/): Lead Designer, Mesh Generator, Potential
Visualizer. Installation and use are in [`fem/README.md`](fem/README.md).

Checks:

```bash
fem/.venv/bin/python -m pytest fem/tests -q
freecadcmd src/freecad/test_regression.py
```

NEURON needs its own environment and a C compiler; see
[`src/neuron/README.md`](src/neuron/README.md).

## Repository map

| path                                                    | what                                           |
| ------------------------------------------------------- | ---------------------------------------------- |
| [`NBF_RADO-SCS_model.FCStd`](NBF_RADO-SCS_model.FCStd)   | the T6–T11 model: anatomy, labels, fibers      |
| [`src/extend/`](src/extend/README.md)                    | builds the T6–T11 anatomy from RADO-SCS        |
| [`src/atlas/`](src/atlas/)                               | tract registration and fiber placement         |
| [`data/fibers/`](data/fibers/)                           | fiber trajectories (JSON, mm)                  |
| [`fem/`](fem/README.md)                                  | meshing, solver, montage, FreeCAD dock panels  |
| [`src/neuron/`](src/neuron/README.md)                    | axon models, field sampling, threshold search  |
| [`src/freecad/`](src/freecad/README.md)                  | Lead Designer: parametric leads with a fit check |
| [`src/ansys/`](src/ansys/README.md)                      | earlier Ansys route, kept as a validation target |
| [`STL_files/`](STL_files/)                               | RADO-SCS 3.0 source geometry, 245 STLs         |
| [`docs/resources.md`](docs/resources.md)                 | reading list with DOIs                         |
| [`fem/TODO.md`](fem/TODO.md)                             | open technical items, with reasoning           |

## Built on

The anatomy is **RADO-SCS 3.0** (Khadka et al. 2020), distributed as STL
geometry; its own documentation lists an open-source current-flow platform as
future work. This repository is an attempt at that platform.

1. N. Khadka et al., "Realistic anatomically detailed open-source spinal cord
   stimulation (RADO-SCS) model," _J. Neural Eng._ 17(2):026033, 2020.
   [doi:10.1088/1741-2552/ab8344](https://doi.org/10.1088/1741-2552/ab8344)
2. C. Geuzaine and J.-F. Remacle, "Gmsh: a three-dimensional finite element mesh
   generator with built-in pre- and post-processing facilities," _Int. J. Numer.
   Methods Eng._ 79(11):1309–1331, 2009.
   [doi:10.1002/nme.2579](https://doi.org/10.1002/nme.2579)
3. M. Malinen and P. Råback, "Elmer finite element solver for multiphysics and
   multiscale problems," in _Multiscale Modelling Methods for Applications in
   Materials Science_, IAS Series vol. 19, Forschungszentrum Jülich, 2013,
   pp. 101–113.
4. G. M. Van Acker et al., "Ventral column spinal cord stimulation for
   refractory back and leg pain: a case series," _Am. J. Phys. Med. Rehabil._
   105(3S), 2026.
   [doi:10.1097/PHM.0000000000002779](https://doi.org/10.1097/PHM.0000000000002779)
5. G. D. Cramer and S. A. Darby, _Clinical Anatomy of the Spine, Spinal Cord,
   and ANS_, 3rd ed., Elsevier Mosby, 2014.
6. I. Busscher et al., "Comparative anatomical dimensions of the complete human
   and porcine spine," _Eur. Spine J._ 19(7):1104–1114, 2010.
7. B. De Leener et al., "PAM50: unbiased multimodal template of the brainstem
   and spinal cord aligned with the ICBM152 space," _NeuroImage_ 165:170–179,
   2018.

## License

The anatomy is CC BY 4.0, from the RADO-SCS release. The code has no license
file yet.
