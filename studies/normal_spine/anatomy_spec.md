# Normal thoracic spine T6-T11 (RADO-SCS extended): anatomy spec

Generated from `src/extend/anatomy_spec.toml` (version 2, 2026-12-21) by `src/extend/render_spec.py`; edit the TOML, not this file.

Merge rule: sizes and positions from measurements in living people; internal shape from histology and the textbook; the assembly and RADO-only structures from RADO, refit to the textbook column. Status *provisional* marks a choice still open.

## Symmetry

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| bilateral_mirror | right -> left across the cord centerline sagittal plane (x = x0), applied to all midline and lateral structures (mirror_set.py)<br>*reason*: removes RADO placement asymmetry (e.g., 3.4 mm T9 left-right root offset) so left-right stimulation comparisons isolate lead geometry and polarity | modeling choice | Cramer & Darby 3e p. 302; Kim et al. 2012; Li et al. 2021 (no systematic left-right thoracic root height offset documented) | decided (2026-12-22) |

## Levels

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| model_vertebrae | T6, T7, T8, T9, T10, T11 |  |  | decided (2026-11-23) |
| naming | paper: RADO's vertebrae are T9-T11; its disc filenames are one level low | rado |  | decided (2026-11-23) |
| segment_map | PAM50_spinal_levels centres in vertebral position (data/pam50_profile.json)<br>*note*: mid-T8 vertebra holds segment T9; the model spans segments T7 (T6 vertebra) to L1-L2 (T11 vertebra) | pam50 | in vivo over the textbook's rule of thumb (p. 70) | measured |

## Column

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| kyphosis_T2_T12_deg | 25<br>*range*: 10, 40 | cramer | p. 211 | decided (2026-11-23) |
| wedge_profile | triangular, peak at T7, sum over T2-T12 = kyphosis; T6..T11 = 3.23, 3.82, 3.27, 2.73, 2.18, 1.64 deg | cramer | p. 211-212 (peaks at T7, none > 5 deg) | decided |
| discs | parallel front to back; the bodies make the curve | cramer | p. 17, 233 | decided |
| body_width_mm | *anchor*: T10<br>*T6*: 24.69<br>*T7*: 25.85<br>*T8*: 26.65<br>*T9*: 27.39<br>*T10*: 29.07<br>*T11*: 32.07<br>*T12*: 34.31 | singh |  | decided |
| shape | RADO's vertebrae and discs, mapped exactly (straighten, re-slab, re-bend) | rado |  | decided |
| top_end | drop the T5 nerve unit (__up3 small bodies cut by the top plane); keep every other small body whole |  |  | decided (2026-11-24) |
| heights | VBHa, VBHc, VBHp per vertebra and the disc height below it (mm)<br>*T6*: 19.1, 18.1, 21.7, 5.3<br>*T7*: 19.8, 19.3, 22.4, 5.2<br>*T8*: 20.1, 19.8, 22.7, 4.9<br>*T9*: 21.4, 21.3, 23.7, 4.8<br>*T10*: 23.3, 22.2, 25.3, 5.9<br>*T11*: 24.2, 24.2, 27.1, 6.1<br>*T12*: 25.6, 25.5, 28.5, 9.3<br>*T5_T6_disc*: 5.3 | busscher | Table 3 | decided |
| soft_tissue_map | smooth version of the column map for roots, vessels, DRG, sympathetic chain (no disc/body height alternation)<br>*reason*: the exact map bends small bodies up to 1.6 mm (vessels) and 1.2 mm (roots) |  |  | decided (2026-11-24) |

## Cord

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| size | Frostell 2016 population-mean transverse (ML) and anteroposterior (AP) cord diameters per vertebral level, linearly interpolated between level centers<br>*width_mm*: T5 8.5; T6 8.4; T7 8.4; T8 8.4; T9 8.5; T10 8.5; T11 8.6; T12 9<br>*depth_mm*: T5 6.4; T6 6.3; T7 6.3; T8 6.4; T9 6.5; T10 6.6; T11 6.7; T12 7<br>*pam50_area_mm2*: T6 34; T7 34.8; T8 35.8; T9 37; T10 37.5; T11 37.2 | frostell | in vivo population meta-analysis (Frostell 2016) avoids PAM50's T11 lateral taper (7.6 mm vs 8.6 mm) and T7-T8 AP thinning (5.8 mm vs 6.3-6.4 mm) | decided (2026-12-21) |
| shape | outline and gray matter traced from Cramer & Darby's line drawing of the T6 segment (left half, mirrored), scaled to the level's PAM50 width and depth; the gray slimmed or filled about its own midlines to the level's gray fraction (commissure and dorsal horn heads keep their drawn width), the ventral fissure cut at the spec's width to the drawn depth<br>*template*: cord_template_t6.json<br>*data*: data/cord_template_t6.json (src/extend/textbook_shapes.py)<br>*previous*: source nolte; data data/histology_shapes.json; use T10, L2; note Fig. 9-6 histology blend with a capsule pushing each horn tip to the pia (replaced 2026-11-26) | textbook | Cramer & Darby 2014, Fig. 9-4 (segment T6, p. 350); thoracic segments look alike (Table 3-2), the lumbar enlargement comes from the larger gray fraction shape from the textbook drawing, size from in-vivo data; no rules stacked on segmented photographs | decided (2026-11-26: the Fig. 9-6 histology blend gave thin horn traces, steps and lumpy outlines) |
| ventral_fissure.depth | histology fraction of the depth, blended by segment (~0.34) | nolte | Fig. 9-6; Cramer p. 69 gives ~3 mm | measured |
| ventral_fissure.width_mm | 0.3 | modeling choice | histology ~0.1-0.15 mm; widened so the mesh can see it | provisional |
| ventral_fissure.white_matter_around_mm | 0.2 | nolte | anterior white commissure between the fissure and the gray commissure | provisional |
| ventral_fissure.contents | CSF (pia and the sulcal arteries not modeled separately) |  |  | provisional |
| lissauer_cap_mm | 0<br>*was*: 0.30 mm white cap (2026-11-24 first build) | cramer + nolte | Fig. 9-16 (C8, L2: the dorsal horn opens onto the dorsolateral surface where the dorsal root enters; Lissauer's tract is the tip zone the entering fibers cross), Fig. 9-6 (the pale horn streak reaches the surface on 3 of 4 sides), Fig. 3-14 the dorsal horn reaches the pia under the dorsal rootlets; Lissauer's tract is not modeled as a separate white cap | decided (2026-11-24: the gray matter extends to the back of the cord where the dorsal roots come in) |
| dorsal_horn | *tip_radius_mm*: value 0.12; source nolte; rule width of the substantia gelatinosa streak near the tip in Fig. 9-6; status provisional<br>*surface_overlap_mm*: value 0.15; source modeling choice; rule the horn is built 0.15 mm past the pia and cut back by the cord surface, so the cut crosses it cleanly and stays continuous after smoothing along the cord; status decided<br>*smoothing_along_cord_mm*: value 1.5; source modeling choice; rule the gray contours and rootlet lines are smoothed along the cord (Gaussian sigma): placed section by section on a 0.02 mm grid, the horn tips zigzagged; status decided<br>*white_matter_pieces*: with both horns at the surface the dorsal funiculus is its own white-matter body (bounded by the horns and the gray commissure) |  | Cramer Fig. 3-14 (T6 segment), Fig. 9-4, Fig. 9-6, Fig. 9-7 each dorsal horn reaches the dorsolateral sulcus, where the dorsal rootlets enter, under Lissauer's cap; horns that stop short are extended along the surface normal | decided (2026-11-24: dorsal horn meets the dorsal roots at the surface) |
| ventral_exit |  |  | Cramer Fig. 3-2 (the ventral root leaves the cord opposite the ventral horn); Fig. 9-6 (the ventral horn itself stays ~0.5-1 mm under the surface) ventral rootlets leave the cord where the ventral horn's lateral (motor) column points at the surface: the surface point along the outward normal from the horn's most ventrolateral gray (direction 45 deg below the lateral axis) | decided (2026-11-24: roots must interface with their horns, Fig. 3-2) |
| gray_matter.lateral_horn | as in the histology (T1-L2/3 segments) |  | Cramer p. 348, 354 | measured |
| gray_matter.clarkes_nucleus | part of the gray matter where the histology shows it (C8-L3, best T10-L2) |  | Cramer p. 354 | measured |
| gray_matter.fraction | PAM50's gray fraction per vertebral level (T6 0.209, T7 0.187, T8 0.177, T9 0.182, T10 0.188, T11 0.265, T12 0.373) | pam50 | the textbook drawing's gray is 22% (schematic); the Fig. 9-6 histology segmentation gave 7-13% but misses the pale substantia gelatinosa of myelin stains (T5's 7% is plainly low); PAM50's in-vivo 17-21% sits between; 13% slimmed the drawing's ventral horns into spikes | provisional (2026-11-26) |
| gray_matter.min_white_mm | 0.3 |  | no gray within 0.30 mm of the surface except at the dorsal horn tips, which reach it | provisional |

## Canal

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| dorsal_csf | T6+50%: 5.5 mm; T8+50%: 5 mm; T11+50%: 4 mm<br>*alternative*: PAM50: T6 5.0, T7 4.5, T8 4.5, T9 4.0, T10 4.0, T11 3.5 mm; previous provisional Hines fit: T8 3.48 mm | holsheimer | dorsal CSF is the primary geometric driver of SCS thresholds; mid-T8 = 5.0 mm interpolated between Holsheimer 1994 T5-T6 (4.0-8.5 mm) and T11 (2.0-6.0 mm) | decided (2026-12-21) |
| ventral_csf | PAM50 per level (T6 1.5, T7-T8 2.5, T9-T10 3.0, T11 4.5 mm on the voxel grid; sub-voxel from the mean contours), floored at min_mm = 2.0 mm<br>*min_mm*: value 2; source holsheimer; status decided (2026-12-21); rule floor of 2.0 mm avoids the previous 1.0 mm ventral pinch against RADO's vertebral bodies; with ventral_bone_gives_way = true the vertebral canal widens ventrally so both ventral CSF (>=2.0 mm) and the 1.70 mm ventral epidural corridor fit cleanly | pam50 |  | decided (2026-12-21) |
| sac | PAM50's mean dural-sac outline per level, its width kept, stretched front and back to the CSF values above | pam50 | in vivo; the cord and the sac come from the same subjects, so they fit each other | provisional |
| dura_thickness_mm | 0.48 | rado |  | decided (unchanged) |
| epidural | *dorsal_mm*: value 2.28; source rado; rule RADO's midline value; the dorsal lead corridor<br>*ventral_mm*: value 1.7; source rado; rule RADO's midline value; a 1.3 mm ventral lead needs it<br>*ventral_bone_gives_way*: value True; rule the ventral epidural keeps its full thickness in front of the dura everywhere; where the backs of the vertebral bodies and discs are closer, the bony canal gives way (the partition carves them). The CSF and dura are not changed for it: room for a 1.32 mm ventral lead 3.5 mm off the midline (the three-lead runs); status decided (2026-11-29)<br>*blend*: dorsal to ventral as (1 + sin theta)/2 around the sides; RADO's own epidural outline kept wherever it is wider<br>*canal_growth*: the bony canal gives way where the sac needs room (epidural has priority over bone)<br>*textbook_note*: Cramer p. 46 gives 4-6 mm front and back (whole spine); infeasible here, not used |  |  | decided (2026-10-16: enlarge the canal for PAM50's sac) |

## Roots

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| rootlet_attachment | dorsal rootlets along the dorsolateral sulcus, ventral rootlets along the ventrolateral sulcus, spread over each segment's length | cramer | p. 69; Fig. 9-7 | decided |
| rootlets_end_at_surface | rootlet tissue ends at the pia; inside the cord the fibers are fibers (NEURON), not root tissue<br>*was*: RADO's rootlets run up to 4.4 mm into the cord (median 68% of each rootlet inside) | cramer | Fig. 9-7, p. 357-358 (large fibers enter medial to Lissauer's tract into the dorsal column) | decided |
| obliquity | each root runs from its segment (PAM50 spinal levels) down to its foramen (RADO, mapped) | pam50 + rado | Cramer p. 70 | decided |
| foramen_part | RADO's DRG, sleeves and spinal nerve, smooth-mapped | rado |  | decided |
| one_body_per_root | dorsal and ventral root of each side and level: one closed body each, sleeve continuous with the dural sac |  |  | decided |

## Sympathetic

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| trunk | one smooth tube per side through RADO's ganglia (chain_demo.trunk_path) | rado |  | decided |
| crossings | the trunk stays whole where vessels cross it: the vessel gives way |  | in the body the intercostal vessels pass behind the trunk; RADO's run through it | decided (2026-11-23: chain must be connected) |
| rami | RADO's rami communicantes, cut at the nerve and continued along their own course through its dural sheath to the root tissue (fit_rami.py); nothing past the root | cramer | p. 243-244, Figs. 6-11, 6-12: the white ramus leaves the ventral ramus close to its origin, gray rami course to the ventral rami | decided (2026-11-27: no tabs through the nerve; 2026-11-29: rami must touch the roots) |

## Nerve_ends

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| lateral | each spinal nerve's lateral end cut flat, core, middle layer and cover in one plane (trim_ends.py) |  |  | decided (2026-11-28: covers must not obstruct the nerve end) |
| junctions | a ventral root ends where it joins its spinal nerve (inside that nerve's root tissue or dural cover): a junction, left whole, never cut | rado |  | decided (2026-11-29: the v16c cuts there left gaps in the meninges) |

## Vessels

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| vessels | none: no vasculature in the model; each vessel's space is the tissue it ran through (assemble_set.py VESSELS = False) | modeling decision, 2026-11-29 |  | decided (after v16b; RADO's vessels, smooth-mapped, through v16) |

## Bone

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| vertebrae | RADO's, exactly mapped; open edges closed; RADO's two 1 mm channels through each body filled (no vessel runs in them) |  |  | decided |
| discs | RADO's, exactly mapped; midline seams closed |  |  | decided |

## Acceptance

| Item | Value | Source | Reference / rule | Status |
|---|---|---|---|---|
| closed | every body watertight: 0 open edges |  |  |  |
| manifold | 0 non-manifold (pinch) edges |  |  |  |
| one_piece | one connected piece per structure (a vessel cut by the sympathetic trunk is reported, not hidden) |  |  |  |
| no_overlap | 0 mm^3 shared by two tissues |  |  |  |
| pockets_mm3 | 1 |  |  |  |
| min_piece_mm3 | 0.1 |  |  |  |
| min_mean_thickness_mm | 0.05 |  |  |  |
| interfaces | neighboring canal tissues share their surfaces exactly (same vertices) |  |  |  |
| review | inspected in FreeCAD before any meshing |  |  |  |

## Sources

- **cramer**: Cramer GD, Darby SA. Clinical Anatomy of the Spine, Spinal Cord, and ANS, 3rd ed. Elsevier/Mosby, 2014 (book page numbers)
- **nolte**: Nolte J. The Human Brain, 5th ed. Mosby, 2002: myelin-stained sections reproduced as Cramer Fig. 9-6
- **frostell**: Frostell A, Hakim R, Thelin EP, Mattsson P, Svensson M. A review of the segmental diameter of the healthy human spinal cord. Front Neurol 2016;7:238 (doi:10.3389/fneur.2016.00238)
- **pam50**: De Leener B, et al. PAM50: unbiased multimodal template of the brainstem and spinal cord. NeuroImage 2018;165:170-179 (SCT 7.3 data); spinal levels from Frostell 2016 / Cadotte 2015
- **busscher**: Busscher I, et al. Comparative anatomical dimensions of the complete human and porcine spine. Eur Spine J 2010;19:1104-1114, Table 3 (6 male cadavers, 72 y, CT)
- **singh**: Singh R, et al. Morphometric measurements of cadaveric thoracic spine in Indian population. 2011 (vertebral body widths)
- **hines**: Hines et al., Thoracic canal morphology on preoperative MRI in SCS patients (provisional reference replaced by Holsheimer 1994)
- **holsheimer**: Holsheimer J, den Boer JA, Struijk JJ, Rozeboom AR. MR assessment of the normal position of the spinal cord in the spinal canal. AJNR 1994;15(5):951-959 (dorsal CSF 4.0-8.5 mm at T5-T6, ~5.0 mm at T8, 2.0-6.0 mm at T11; ventral CSF ~2.0-2.5 mm thoracic)
- **kim**: Kim JH, et al. Anatomical study of the thoracic spinal nerve roots and dorsal root entry zone. J Korean Neurosurg Soc 2012 (16 cadavers)
- **li**: Li B, et al. Utilizing pre-operative MR imaging and adapting optimal needle puncture approach to improve radiofrequency ablation fraction of thoracic dorsal root ganglia. Sci Rep 2021;11:18589
- **rado**: Khadka N, et al. Realistic anatomically detailed open-source spinal cord stimulation (RADO-SCS) model. J Neural Eng 2020;17:026033
