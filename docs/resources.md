# Reading list: from the field to the axon

Background for the activation stage of the pipeline: how an extracellular field excites a myelinated
axon, the axon model used in `src/neuron`, and how spinal cord stimulation studies have used both.
Suggested path: 1 → 3 → 5 → 7, then the rest as needed.

## The mechanism: why an axon fires where the voltage bends

1. **Activating function** — [Wikipedia](https://en.wikipedia.org/wiki/Activating_function).
   The short version: the drive on a fiber is the second difference of the extracellular voltage along
   it, evaluated at the nodes of Ranvier.
2. **Rattay F (1989).** Analysis of models for extracellular fiber stimulation.
   *IEEE Trans Biomed Eng* 36(7):676–682. doi:10.1109/10.32099
   ([PubMed](https://pubmed.ncbi.nlm.nih.gov/2744791/)). The original derivation, with monopolar,
   bipolar and ring electrodes.
3. **Rattay F (1999).** The basic mechanism for the electrical stimulation of the nervous system.
   *Neuroscience* 89 ([ModelDB citation](https://modeldb.science/citations/137971)). A readable
   review, including why fiber ends and bends excite more easily and why either polarity can excite.

## The axon model

4. **McIntyre CC, Richardson AG, Grill WM (2002).** Modeling the excitability of mammalian nerve
   fibers: influence of afterpotentials on the recovery cycle. *J Neurophysiol* 87(2):995–1006.
   doi:10.1152/jn.00353.2001. The MRG double-cable model (nodes, paranodes, internodes) used in
   `src/neuron`; its geometry table gives the internode length per fiber diameter.

## Spinal cord stimulation and the roots

5. **Struijk JJ, Holsheimer J, Boom HBK (1993).** Excitation of dorsal root fibers in spinal cord
   stimulation: a theoretical study. *IEEE Trans Biomed Eng* 40(7):632–639. doi:10.1109/10.237693.
   Dorsal root fibers have lower thresholds than dorsal column fibers, mainly near where they enter
   the cord; fiber curvature, angle and the dorsal CSF layer set the threshold.
6. **Rattay F, Minassian K, Dimitrijevic MR (2000).** Epidural electrical stimulation of posterior
   structures of the human lumbosacral cord: 2. quantitative analysis by computer modeling.
   *Spinal Cord* 38:473–489 ([PDF](https://www.nature.com/articles/3101039.pdf)). Root recruitment
   in humans, analyzed with the activating function.
7. **Ladenbauer J, Minassian K, Hofstoetter US, Dimitrijevic MR, Rattay F (2010).** Stimulation of
   the human lumbar spinal cord with implanted and surface electrodes: a computer simulation study.
   *IEEE Trans Neural Syst Rehabil Eng* 18(6):637–645
   ([record](https://repositum.tuwien.at/handle/20.500.12708/13378)). Reports low-threshold sites
   where root fibers exit the spinal canal, as well as where they enter the cord.

## The whole pipeline, as others have built it

8. **Khadka N, Liu X, Zander H, Swami J, Rogers E, Lempka SF, Bikson M (2020).** Realistic
   anatomically detailed open-source spinal cord stimulation (RADO-SCS) model. *J Neural Eng*
   17(2):026033. doi:10.1088/1741-2552/ab8344. Source CAD anatomy and thoracic SCS modeling
   benchmark.
9. **Capogrosso M, Wenger N, Raspopovic S, et al. (2013).** A computational model for epidural
   electrical stimulation of spinal sensorimotor circuits. *J Neurosci* 33(49):19326–19340.
   doi:10.1523/JNEUROSCI.1688-13.2013
   ([open-access PDF](https://infoscience.epfl.ch/record/195416/files/Pub_JNeuroscience2013.pdf?version=1),
   [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC6618777)). The same finite element + axon approach,
   in rat.
10. **Van Acker GM 3rd, Kim CH (2023).** Ventral column spinal cord stimulation for postlumbar
    laminectomy syndrome. *Am J Phys Med Rehabil* 102(10):e144–e147.
    doi:10.1097/PHM.0000000000002268. Clinical case report motivating the dorsal vs. ventral lead
    comparison.
11. **Zhang TC, Janik JJ, Grill WM (2014).** Modeling effects of spinal cord stimulation on
    wide-dynamic range dorsal horn neurons: influence of stimulation frequency and GABAergic
    inhibition. *J Neurophysiol* 112(3):552–567. doi:10.1152/jn.00254.2014. Biophysical dorsal
    horn synaptic circuit model for extending direct fiber recruitment to indirect modulation.
12. **Systematic review of spinal cord stimulation computational models, 1980s–2022**
    ([PMC10259770](https://pmc.ncbi.nlm.nih.gov/articles/PMC10259770)). How the field builds,
    personalizes and standardizes these models.

## Hands-on

13. **NEURON's `extracellular_stim_and_rec` example**
    ([forum thread](https://www.neuron.yale.edu/phpBB/viewtopic.php?p=20557)). How an external field
    is applied to a model axon in code, as `src/neuron/stimulation.py` does.

## Anatomy and verification references

- **Cramer GD, Darby SA (2014).** *Clinical Anatomy of the Spine, Spinal Cord, and ANS*, 3rd ed.
  Elsevier Mosby. Rootlets on the dorsolateral sulcus (p. 66); the dural root sleeve and its
  continuity with the epineurium at the lateral border of the intervertebral foramen (p. 52); the
  meninges and dural root sleeves (p. 80, Fig. 3-12); the dorsal root entry zone (pp. 357–358).
- **Frostell A, Hakim R, Thelin EP, Mattsson P, Svensson M (2016).** A review of the segmental
  diameter of the healthy human spinal cord. *Front Neurol* 7:238. doi:10.3389/fneur.2016.00238.
  Level-by-level cord width and anteroposterior diameter reference across the thoracic vertebral
  column.
- **Holsheimer J, den Boer JA, Struijk JJ, Rozeboom AR (1994).** MR assessment of the normal
  position of the spinal cord in the spinal canal. *AJNR Am J Neuroradiology* 15(5):951–959
  ([PubMed](https://pubmed.ncbi.nlm.nih.gov/8067675/)). Reference for dorsal and ventral CSF layer
  thickness and dural sac positioning.
- **De Leener B, Fonov VS, Collins DL, Callot V, Stikov N, Cohen-Adad J (2018).** PAM50: Unbiased
  multimodal template of the brainstem and spinal cord aligned with the ICBM152 space. *NeuroImage*
  165:170–179. doi:10.1016/j.neuroimage.2017.10.041. Tract atlas used to register white-matter
  pathways onto the thoracic cord.
- **Roache PJ (1994).** Perspective: A method for uniform reporting of grid refinement studies.
  *J Fluids Eng* 116(3):405–413. doi:10.1115/1.2910291. Standard Grid Convergence Index (GCI)
  methodology for finite element mesh convergence reporting.

## Machine learning & surrogate modeling for neuromodulation

### Domain papers (axon & stimulation surrogates)

- **Peterson EJ, Izad O, Tyler DJ (2011).** Predicting myelinated axon activation using spatial
  characteristics of the extracellular field. *J Neural Eng* 8(4):046030.
  doi:10.1088/1741-2560/8/4/046030. Classic foundation showing how spatial features of the
  extracellular potential predict MRG axon thresholds orders of magnitude faster than full NEURON
  integration.
- **Li H, Wang S, Luo X, Jiang C, Zhang B (2025).** Versatile neural activation predictor with
  axon structure tailoring capability enabling personalized neuromodulation computation.
  *IEEE Trans Neural Syst Rehabil Eng* 33. doi:10.1109/TNSRE.2025.3614215. Deep-learning surrogate
  generalizing across axon geometry and field profiles.
- **Alberto J, Norbom BD, Golabek JE, Wong JK, Schiefer MA, Patrick EE (2026).** Comparison of
  machine learning surrogate models for prediction of single-fiber activation in deep brain
  stimulation. *Deep Brain Stimulation*. doi:10.1016/j.jdbs.2026.08.003. Practical comparison of
  tree-based (XGBoost), MLP, and 1D-CNN surrogates on MRG axon activation.

### Foundations & practical tools (recommended learning path)

1. **Tabular baselines & core ML:** [scikit-learn User Guide](https://scikit-learn.org/stable/user_guide.html)
   and [XGBoost documentation](https://xgboost.readthedocs.io/) — best starting point for Tier 1
   threshold regression from engineered `V(s)` / activating-function features (`max Δ²V`, peak `|V|`,
   fiber diameter, pulse width).
2. **1D neural models on raw `V(s)` profiles:** [PyTorch Tutorials](https://pytorch.org/tutorials/)
   and *fast.ai Practical Deep Learning for Coders* ([course.fast.ai](https://course.fast.ai/)) —
   hands-on path to training a lightweight 1D CNN / MLP mapping sampled extracellular potential
   profiles directly to `I_th` and initiation site.
3. **Gaussian processes, surrogates & active learning (Tier 2 — expensive HPC runs):**
   - **Gramacy RB (2020).** *Surrogates: Gaussian Process Modeling, Design, and Optimization for
     the Applied Sciences*. Chapman & Hall/CRC ([bookdown online](https://bookdown.org/rbg/surrogates/)).
     The best single textbook on building surrogates for expensive physics simulations (FEM/NEURON)
     with calibrated uncertainty and sequential design / active learning.
   - **Balandat M, Karrer B, Jiang DR, et al. (2020).** BoTorch: A framework for efficient
     Monte-Carlo Bayesian optimization. *Adv Neural Inf Process Syst (NeurIPS)* 33
     ([botorch.org](https://botorch.org/)). Practical PyTorch library for GP surrogates,
     multi-objective optimization (e.g., maximizing spinothalamic selectivity while constraining
     ventral-root recruitment), and active learning.
