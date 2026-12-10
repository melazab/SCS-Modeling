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

8. **Capogrosso M, Wenger N, Raspopovic S, et al. (2013).** A computational model for epidural
   electrical stimulation of spinal sensorimotor circuits. *J Neurosci* 33(49):19326–19340.
   doi:10.1523/JNEUROSCI.1688-13.2013
   ([open-access PDF](https://infoscience.epfl.ch/record/195416/files/Pub_JNeuroscience2013.pdf?version=1),
   [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC6618777)). The same finite element + axon approach,
   in rat.
9. **Systematic review of spinal cord stimulation computational models, 1980s–2022**
   ([PMC10259770](https://pmc.ncbi.nlm.nih.gov/articles/PMC10259770)). How the field builds,
   personalizes and standardizes these models.

## Hands-on

10. **NEURON's `extracellular_stim_and_rec` example**
    ([forum thread](https://www.neuron.yale.edu/phpBB/viewtopic.php?p=20557)). How an external field
    is applied to a model axon in code, as `src/neuron/stimulation.py` does.

## Anatomy used in the model

- **Cramer GD, Darby SA (2014).** *Clinical Anatomy of the Spine, Spinal Cord, and ANS*, 3rd ed.
  Elsevier Mosby. Rootlets on the dorsolateral sulcus (p. 66); the dural root sleeve and its
  continuity with the epineurium at the lateral border of the intervertebral foramen (p. 52); the
  meninges and dural root sleeves (p. 80, Fig. 3-12); the dorsal root entry zone (pp. 357–358).
