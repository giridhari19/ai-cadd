# AI-Assisted Computational Drug Discovery for Hereditary Transthyretin Amyloidosis: Integrating Knowledge Graph-Based Drug Repurposing, Structure Prediction and Conformational Ensemble Analysis

## Table of Contents

- [Abstract](#abstract)
- [Computational Workflow](#computational-workflow)
- [Methodology and Stage-wise Results](#methodology-and-stage-wise-results)
  - [TxGNN-based Drug Repurposing](#txgnn-based-drug-repurposing)
  - [Docking and CNN-based Rescoring using GNINA](#docking-and-cnn-based-rescoring-using-gnina)
  - [AI-based Protein-Ligand Complex Prediction using Boltz-2](#ai-based-proteinligand-complex-prediction-using-boltz-2)
  - [Conformational Ensemble Exploration using BioEmu2](#conformational-ensemble-exploration-using-bioemu2)
- [Integrated Results](#integrated-results)
  - [Equol](#equol)
  - [Cuminyl-HBH](#cuminyl-hbh)
- [Limitations](#limitations)
- [Future Directions](#future-directions)
- [Reproducibility and Technical Documentation](#reproducibility-and-technical-documentation)
- [References](#references)

## Abstract

Hereditary transthyretin amyloidosis (hATTR) is a progressive disorder characterized by the destabilization and dissociation of transthyretin (TTR) tetramers, followed by protein misfolding and amyloid fibril formation. Therapeutic strategies targeting TTR tetramer stabilization have demonstrated clinical relevance, highlighting the need to identify additional potential therapeutic compounds. [[1]](#references)

This project explores an integrated artificial intelligence-assisted computational drug discovery workflow for identifying and evaluating potential TTR-stabilizing compounds, with a focus on hATTR and the ATTRV122I variant. The workflow combines multiple AI-driven approaches across different stages of drug discovery. TxGNN, a knowledge graph-based drug repurposing framework, was employed to prioritize candidate compounds based on biomedical relationships. Structural evaluation incorporated molecular docking and convolutional neural network-based rescoring using GNINA, alongside diffusion-based protein-ligand complex structure prediction using Boltz-2. BioEmu2 was further explored to generate conformational ensembles of TTR structures and investigate potential ligand-associated effects on protein conformational behavior.

The study examined the applicability of these complementary computational approaches to TTR-targeted drug discovery, identifying promising computational observations alongside limitations arising from knowledge graph coverage, structure prediction variability and the interpretation of conformational ensembles. Overall, this work demonstrates an exploratory multi-method framework for AI-assisted drug repurposing and structural evaluation of potential therapeutics for hATTR, while highlighting the importance of critical assessment and experimental validation of computational predictions.

## Computational Workflow

The project uses TxGNN to prioritize existing drug candidates for ATTRV122I. The prioritized compounds are then examined through two complementary structural approaches: GNINA docking with CNN-based refinement, and Boltz-2 complex prediction. Selected GNINA complexes are further explored using BioEmu2 propagation and ProLIF interaction analysis.

```mermaid
flowchart TD
    A["hATTR / ATTRV122I"] --> B["TxGNN drug repurposing"]
    B --> C["Candidate prioritization and ligand preparation"]
    C --> D["GNINA docking and CNN refinement"]
    C --> E["Boltz-2 constrained complex prediction"]
    D --> F["Docked-pose and interaction analysis using PLIP"]
    E --> G["Predicted-complex and interaction analysis using PLIP"]
    D --> H["BioEmu2: 100 ns-lagged propagation"]
    H --> I["ProLIF interaction fingerprints and barcodes"]
    F --> J["Integrated candidate assessment"]
    G --> J
    I --> J
```

The GNINA and Boltz-2 branches are complementary analyses rather than consecutive steps. BioEmu2 was applied to selected GNINA-derived complexes in this project; it was not used as a downstream step of Boltz-2.

## Methodology and Stage-wise Results

This section summarizes the objective, main steps and key observations from each stage. Detailed scripts, parameter settings and reproduction notes will be linked in separate technical documents.

### TxGNN-based Drug Repurposing

#### Objective

TxGNN is a knowledge graph-based model designed to predict potential drug-disease relationships. In this project, it was used to rank existing drug entities that could be investigated as potential candidates for hATTR. These predictions support the ligand-acquisition stage of the workflow. They are computational predictions and do not mean that every predicted compound has completed clinical toxicology testing or is approved for human use. [[3]](#references)

#### Approach

- The knowledge graph dataset and training workflow were obtained from the [original TxGNN repository](https://github.com/mims-harvard/TxGNN).
- A local model was trained using the repository's training script, the `complex_disease` split and random seed `42`.
- Predictions were generated for the ATTRV122I disease node and ranked using the TxGNN prediction score. The node identifiers used in the dataset were `disease_id = 19441` and `graph_index = 6669`.
- The ranked predictions were joined to their corresponding drug names and DrugBank identifiers using the repository's original `node.csv` file and pandas.
- The top 40 ranked compounds were taken forward for ligand acquisition. DrugBank identifiers were matched to PubChem records to obtain compound information and SMILES strings.
- Ligands were protonated at pH 7.4 using Dimorphite-DL [[9]](#references), and 3D conformers were generated using RDKit. Compounds exceeding either 600 Da molecular weight or 10 rotatable bonds were excluded to reduce the number of candidates unlikely to fit the TTR binding pocket.
- The retained ligand structures were saved as SDF files. A companion table recorded the PubChem CID, protonated SMILES and common name for each compound.

#### Model Validation Metrics

The following metrics were reported for the model's relation-prediction validation:

| Relation | AUROC | AUPRC | Accuracy | Sensitivity | Specificity | F1-score |
|---|---:|---:|---:|---:|---:|---:|
| Indication | 0.827 | 0.088 | 0.927 | 0.483 | 0.929 | 0.048 |
| Contradiction | 0.752 | 0.202 | 0.890 | 0.418 | 0.905 | 0.129 |
| Off-label use | 0.820 | 0.120 | 0.912 | 0.490 | 0.914 | 0.076 |

Although the AUROC and accuracy values were comparatively high, sensitivity and F1-scores were low across all three relation types. AUPRC was also low for indication and off-label-use predictions. This suggests that the model did not identify positive relationships consistently, and that accuracy alone would give an incomplete picture of its performance. These validation metrics describe relation prediction; they do not directly validate the individual hATTR candidate predictions.

#### Results and Observations

The model generated a ranked list of candidate drugs for ATTRV122I. However, established hATTR therapies were not highly ranked:

| Established therapy | TxGNN rank |
|---|---:|
| Tafamidis | 1,860 |
| Patisiran | 3,045 |
| Inotersen | 6,756 |

These therapies should not all be described as TTR binders: tafamidis is a TTR tetramer stabilizer, whereas patisiran and inotersen reduce TTR production through gene-silencing mechanisms. [[1]](#references)

The full table with the results can be seen under [`attrV122I_ranked_scores.csv`](./TxGNN/attrV122I_ranked_scores.csv)

Some highly ranked entries were large molecules, including recombinant antibodies, which are not straightforward candidates for a small-molecule TTR binding-pocket screen. This was one reason for applying molecular-weight and rotatable-bond filters before ligand preparation. The low ranking of established therapies also highlighted the possible effect of knowledge-graph coverage and connectivity on the predictions; this is discussed further under [Limitations](#limitations).

The locally produced model checkpoint was much smaller than the original pretrained checkpoint released by the TxGNN authors. Checkpoint size alone does not establish that training was incomplete, but it does make a direct comparison with the authors' pretrained model an important future step.

### Docking and CNN-based Rescoring using GNINA

#### Objective

Molecular docking predicts possible ligand poses in a protein binding site and scores them using an empirical scoring function. However, a favourable docking score does not necessarily mean that the predicted pose is close to a biologically realistic binding pose. GNINA combines docking with convolutional neural network (CNN) scoring to assess pose quality and predicted affinity. In this project, GNINA's `refinement` mode was used, meaning that CNN scoring contributed to pose refinement as well as final ranking. [[4]](#references)

The GNINA outputs describe different properties: `CNNscore` estimates pose quality, `CNNaffinity` is a predicted affinity in pK units, and `CNN_VS` combines the pose score and predicted affinity. These values should not be treated as interchangeable with the empirical Vina energy, which is reported in kcal/mol. [[12]](#references)

#### Approach

- The V122I transthyretin structure **PDB 4HIQ** was used as the receptor. This structure contains the V122I TTR variant in complex with AG10 (acoramidis). [[11]](#references)
- The receptor was prepared with hydrogens using PDB2PQR at pH 7.4. [[10]](#references)
- Docking was carried out with an exhaustiveness of `32` and GNINA's `refinement` CNN-scoring mode.
- The co-crystallized ligand was used to define the docking box with `autobox_ligand` and a padding of 10 Å, allowing space for candidate ligands of different sizes.
- Docked poses were saved as SDF files. A Python script extracted the Vina energy, CNNscore, CNNaffinity, CNN_VS and CNN affinity variance into a table for comparison.
- Protein-ligand contacts were examined using PLIP. [[7]](#references)

#### Results

Redocking the co-crystallized acoramidis ligand reproduced its crystallographic pose with an RMSD of 0.44 Å for the top-ranked pose. Tafamidis and acoramidis, used as known-binder controls, also produced high CNN scores and predicted CNN affinities.

Two additional candidates were selected for more detailed interaction analysis based on their combined docking and CNN results:

| TxGNN rank | Candidate | Pose | Vina energy (kcal/mol) | CNNscore | CNNaffinity (pK) | CNN_VS | CNN affinity variance |
|---:|---|---:|---:|---:|---:|---:|---:|
| 26 | [Equol (CID 91469)](https://pubchem.ncbi.nlm.nih.gov/compound/91469) | 3 | -8.088 | 0.789 | 6.412 | 5.059 | 0.252 |
| 13 | [Cuminyl-HBH (CID 9549223)](https://pubchem.ncbi.nlm.nih.gov/compound/9549223) | 7 | -7.394 | 0.673 | 6.198 | 4.169 | 0.056 |

*Cuminyl-HBH* is used here as a short label for **4-hydroxy-N'-(4-isopropylbenzyl)benzohydrazide**.
The full table can be viewed in [`combined_result.csv`](./GNINA/docked/combined_result.csv)
Further analysis into the interactions are made under [Integrated Results](#integrated-results)

#### Observations

The docking energy and CNN outputs did not always rank poses in the same way. This is expected because they estimate different properties: the Vina energy is an empirical scoring term, CNNscore estimates pose quality, and CNNaffinity is a model-predicted pK value. In particular, a positive CNNaffinity value is not a positive binding energy; it is a pK-scale prediction. A high CNNscore is also not experimental evidence of binding.

Some screened ligands were larger than the co-crystallized acoramidis molecule and therefore required careful visual and interaction-based inspection to check whether their poses were accommodated plausibly by the binding pocket. CNN-based ranking was treated as an additional prioritization step rather than proof that a compound binds TTR.

### AI-based Protein-Ligand Complex Prediction using Boltz-2

#### Objective

Boltz-2 was explored as a complementary approach to docking. Rather than starting from a docked ligand pose, it predicts a protein-ligand complex structure from the protein sequence and ligand representation, with optional pocket constraints. Its affinity module also provides model-based estimates of binding likelihood and affinity. [[5]](#references)

#### Approach

- The mature TTR protein sequence and each candidate's SMILES string were submitted to the hosted NVIDIA NIM Boltz-2 API.
- A pocket constraint was applied to residues 17, 108, 110, 117 and 119 of chain A to guide the ligand towards the TTR binding pocket without explicitly fixing its pose.
- Default API settings were used. The hosted API used for this work did not provide a user-controlled random seed, so repeated predictions could vary.
- The predicted complex was arranged as a TTR tetramer containing one ligand, and the model's confidence and affinity-related outputs were collected for analysis.
- Selected predicted complexes were examined using PLIP to identify protein-ligand interactions.

#### Results

Boltz-2 generated unliganded TTR structures that aligned well with the 4HIQ reference structure, with chain-wise RMSD values of approximately 0.32-0.80 Å.

However, known binders such as tafamidis and acoramidis did not consistently receive high values from the model's `affinity_probability_binary` output. This made the probability score less reliable as a stand-alone filter for this particular target. An initial threshold of 0.70 was used to shortlist candidate predictions; the following results were examined:

| PubChem CID | Candidate | Confidence | Predicted IC50 (nM) | Derived ΔG (kcal/mol) | Affinity probability |
|---:|---|---:|---:|---:|---:|
| 11742 | p-Cumylphenol | 0.88346 | 350.69 | -8.80473 | 0.77734 |
| 24958200 | Niraparib | 0.88883 | 283.87 | -8.92973 | 0.73828 |
| 9549223 | Cuminyl-HBH | 0.86291 | 455.20 | -8.65021 | 0.69531 |

**Note:** Cuminyl-HBH's affinity probability (0.69531) is slightly below the stated 0.70 threshold. It is therefore a borderline result, not a candidate that passed that cutoff. The IC50 estimates and derived ΔG values are model-derived quantities; the ΔG values were calculated from predicted IC50-like values and are not direct free-energy calculations or experimental measurements.

The full result table can be seen in [`affinities.csv`](./Boltz-2/boltzout/affinities.csv). It also includes more confidence metrics.
Further analysis into interactions are made under [Integrated Results](#integrated-results)

#### Observations

Unconstrained predictions sometimes placed ligands outside the expected binding pocket, and results for known binders varied between runs. Pocket constraints were therefore introduced to make the predictions more focused. However, some larger ligands became deeply embedded in the tetramer, with predicted contacts extending across three or four protein chains. In some cases, this was accompanied by visible deformation of the protein assembly.

The TTR thyroxine-binding sites are formed at the interface between dimers, so ligand placement and interactions across the tetramer need to be interpreted in the context of the known pocket geometry. [[2]](#references) Predictions involving substantial protein deformation or unusual multi-chain contacts were treated cautiously rather than accepted as plausible binding modes.

### Conformational Ensemble Exploration using BioEmu2

#### Objective

BioEmu2 is a diffusion-based model that can generate protein structures, sample conformational ensembles and propagate starting structures to time-lagged endpoints. [[6]](#references) The specific BioEmu2 propagation workflow used here generated independent structures at a specified time lag from a starting complex, rather than a continuous, explicit-solvent trajectory. BioEmu2 has a separate workflow for constructing time-ordered trajectories, but that was not used in this project. The 32 output structures therefore represent independent 100 ns-lagged endpoints, not 32 successive frames from one 100 ns simulation. [[13]](#references)

The initial idea was to use BioEmu2's guided sampling to explore TTR tetramer dissociation. A custom one-sided harmonic bias was designed to penalize distances below a target separation between the centroids of two TTR subunit groups. This bias was added to the model's sampling guidance through a gradient-based `GuidedFKSampler`.

Although the bias could drive the subunits apart, parameter tuning did not produce a meaningful and consistent difference between wild-type and ATTRV122I TTR. The approach was therefore not considered reliable for evaluating the stabilizing effect of candidate ligands. The project then shifted to using BioEmu2 for an exploratory assessment of ligand-protein interaction patterns in selected GNINA-derived complexes.

#### Approach

- Selected GNINA protein-ligand complexes were converted to CIF format and passed through the BioEmu2 system-preparation workflow.
- Each complex was run using unsteered propagation to generate 32 independent endpoints at a 100 ns lag, with seed `320`.
- The resulting structures were analysed using ProLIF to identify ligand-protein interactions. [[8]](#references)
- The GNINA-derived files did not retain all ligand bond-order and hydrogen information needed for the interaction analysis. Ligand chemistry was therefore reconstructed from the original SMILES using RDKit and MDAnalysis before ProLIF analysis.
- Interaction fingerprints across the generated structures were summarized as interaction barcodes to help visualize which contacts appeared repeatedly in the sampled ensemble.

#### Results
**AG10 (X-Ray Crystal pose from 4HIQ)**
    ![4HIQ-barcode](./Bioemu2/4hiq_interaction_barcode.png)   
As a control, the 4HIQ structure with its co-crystallized AG10 ligand was analysed. As shown in the interaction barcode, AG10 consistently maintains hydrophobic interactions with LYS15 (77% of 31 frames) & intermittently with LEU110 (47.1% of 31 frames) of both chains A and B. It also forms hydrogen bonds with LYS15 (39% of 31 frames) and intermittently with SER117 (47.5% of 31 frames) of both chains A and B.

**Tafamidis (docking control)**
    ![tafamidis-barcode](./Bioemu2/tafamidis_interaction_barcode.png)   
As a second control, Tafamidis docked with the TTR protein was analysed to validate our docking approach and determine whether pose 1 obtained via GNINA retained favourable interactions. As shown in the interaction barcode, Tafamidis maintains its characteristic salt bridge interaction with LYS15 (70% of 31 frames) of both chains C and D [[14]](#references). It also exhibits hydrophobic interactions with LYS15 (87.5% of 31 frames) and LEU110 (78% of 31 frames) of both chains C and D. Additionally, intermittent hydrogen bonding with LYS15 (38% of 31 frames) of both chains C and D was observed.   
*Note: The chain IDs differ from those in the original 4HIQ structure because they were renamed during BioEmu2 system preparation. This applies to all docked complexes.*

**Equol**
    ![Equol-barcode](./Bioemu2/equol_interaction_barcode.png)   
Candidate drug Equol was evaluated next. It shows consistent hydrophobic interactions with LYS15 (88.5% of 31 frames) and LEU110 (97% of 31 frames) of chains C and D. Apart from these interactions, no other consistently observed strong interactions were noted.

**Cuminyl-HBH**
    ![4hydroxy-barcode](./Bioemu2/4hydroxy_interaction_barcode.png)   
Candidate drug Cuminyl-HBH was evaluated next. It shows intermittent (42% over 31 frames) ionic interactions with LYS15 of chains C and D, along with intermittent hydrophobic interactions with LYS15 (57.5% of 31 frames) and LEU110 (62.5% of 31 frames).
The presence of these interactions is a promising observation, suggesting that Cuminyl-HBH may be worth further investigation as a potential TTR-binding candidate. However, the intermittent nature of these interactions indicates that their consistency across the sampled conformations is lower than that observed for the control compounds.


#### Observations

The interaction barcodes summarize how often an interaction appeared across the sampled endpoints. Since the structures were independent 100 ns-lagged samples rather than successive trajectory frames, the frequency of an interaction should not be interpreted as its continuous lifetime or persistence over 100 ns.

The earlier steered-dissociation experiment was also limited: although the custom bias induced subunit separation, the resulting wild-type and ATTRV122I comparisons were not sufficiently different or consistent to support conclusions about ligand-mediated stabilization. The BioEmu2 results are therefore presented as exploratory conformational and interaction analysis, not as a demonstration of TTR tetramer dissociation or stabilization.

## Integrated Results
### Equol:
Equol initially showed favourable GNINA results, with favourable binding affinity and CNN scores among its top poses. It also showed strong hydrophobic interactions with LEU110 of chains C and D, along with hydrogen bonding with LYS15 of both chains. Pose 3 was analysed due to its favourable combination of binding affinity and CNN score.
However, BioEmu2 interaction analysis showed that the hydrogen bonding was very intermittent, while the hydrophobic interactions were more consistently observed. This makes Equol a less convincing candidate in terms of maintaining the interaction pattern seen in its docked pose, particularly when compared with the control samples. This highlights how favourable interactions in a docked structure do not necessarily indicate that those interactions will remain consistent across different protein conformations.

### Cuminyl-HBH:
Cuminyl-HBH was initially a comparatively weaker candidate based on its GNINA results, with weaker docking affinity and favourable CNN scores. Its docked pose also showed strong hydrophobic interactions with LEU17 and LEU110 of chains C and D.
However, BioEmu2 analysis revealed intermittent ionic interactions with LYS15 of chains C and D, similar in interaction type and location to the interaction observed with the control Tafamidis. This interaction was observed in approximately 42% of the 31 analysed frames. This makes Cuminyl-HBH a promising candidate for further investigation. However, the similarity in observed interactions does not establish similar binding behaviour, particularly since the interaction was intermittent. Further testing would be required to investigate its potential as a TTR stabilizer.

### Boltz-2 Results:
The Boltz-2 results are reported separately due to the various [limitations](#boltz-2-prediction-variability-and-pocket-constraints) of the methodology.
Cuminyl-HBH was among the relatively higher-ranking candidates in terms of Affinity Probability, with a score of 0.695. Although this was slightly below the 0.70 threshold used for selecting candidates for further analysis, it was close to the threshold, which was itself only marginally exceeded by several of the selected candidates. However, the predicted pose did not showcase strong favourable interactions comparable to those observed in the GNINA-docked pose.

## Limitations

### Knowledge-graph coverage and TxGNN predictions

The prioritization of established hATTR therapies was limited by the coverage and connectivity of the underlying knowledge graph. Although tafamidis, patisiran and inotersen appeared in the prediction results, they were not ranked among the highest-priority candidates. One possible reason is that direct drug-disease relationships and disease-specific therapeutic evidence for hATTR or ATTRV122I may be absent or incompletely represented in the graph. The model may therefore fail to recover established clinical relationships when those links are not available in its input data. Low rankings should not be interpreted as evidence that an established therapy is ineffective.

The relation-validation metrics also showed low sensitivity and F1-scores. In addition, the local checkpoint was not compared directly with the original pretrained TxGNN checkpoint. These factors limit how confidently the ranking can be interpreted.

### GNINA scoring and pose interpretation

GNINA's CNN outputs and the empirical Vina energy describe different aspects of a predicted pose. A favourable CNNscore or CNNaffinity does not confirm binding, and a favourable docking energy alone does not confirm a biologically correct pose. The CNN model may also have limitations when applied to a target pocket that differs from the examples represented in its training data. A direct comparison with Vina-only docking was not performed in this project.

### Boltz-2 prediction variability and pocket constraints

Boltz-2 predictions varied between runs, and the hosted API used here did not allow a fixed seed. Pocket constraints helped guide ligands towards the expected TTR binding site, but they did not eliminate unrealistic placements. Some larger ligands were accommodated through substantial protein deformation or unusually extensive contacts across the tetramer. Predicted confidence and affinity values should therefore be interpreted alongside the structure and interaction pattern, not in isolation.

Known binders to TTR protein were deemed as false binders by the `affinity_prob_binary` parameter of Boltz-2 which is biologically incorrect. This is the case even when pocket constraints were used to make favourable interactions were used suggesting issues with the evaluation metrics.

### BioEmu2 sampling and interpretation

The BioEmu2 workflow used here generated independent propagated endpoints rather than a continuous MD trajectory. Interaction-barcode frequencies describe recurrence across these sampled structures; they do not provide interaction lifetimes, kinetic rates or direct measures of tetramer stability. The guided dissociation experiment was also unable to distinguish wild-type and ATTRV122I behaviour reliably under the tested settings. BioEmu2 outputs are model-generated structures and should not be treated as direct experimental or conventional MD evidence.

### Overall scope

This project is entirely computational. No experimental binding assay, TTR tetramer-stability assay or cellular validation was performed. The compounds discussed are therefore computational candidates for further investigation, not experimentally validated TTR stabilizers or therapeutic hits.

## Future Directions

- Compare the locally trained TxGNN model with the original pretrained checkpoint released by the authors, using compatible graph data and entity mappings.
- Compare GNINA's CNN-refined results with Vina-only docking to assess how much the CNN stage changes pose selection and candidate ranking.
- Run Boltz-2 locally, where possible, to improve control over random seeds and test the use of experimentally determined TTR structures as templates.
- Investigate wild-type and ATTRV122I TTR complexes with and without selected ligands using conventional molecular dynamics and, where justified, enhanced-sampling approaches. High-temperature simulations would require careful controls and should not be interpreted as direct measurements of physiological kinetics.

## Reproducibility and Technical Documentation

Detailed implementation notes, scripts, input preparation steps and parameter settings will be added in separate documents. Links will be added here as those documents are finalized.

- **TxGNN:** training, disease-node selection, prediction ranking and ligand acquisition.
- **GNINA:** receptor preparation, docking, CNN scoring and pose analysis.
- **Boltz-2:** API input preparation, pocket constraints and output analysis.
- **BioEmu2:** system preparation, guided-sampling tests, propagation and ProLIF analysis.

## References

1. Yokoyama, T., & Mizuguchi, M. (2020). [Transthyretin Amyloidogenesis Inhibitors: From Discovery to Current Developments](https://doi.org/10.1021/acs.jmedchem.0c00934). *Journal of Medicinal Chemistry, 63*(23), 14228-14242.
2. Tomar, D., Khan, T., Singh, R. R., Mishra, S., Gupta, S., Surolia, A., & Salunke, D. M. (2012). [Crystallographic Study of Novel Transthyretin Ligands Exhibiting Negative-Cooperativity between Two Thyroxine Binding Sites](https://doi.org/10.1371/journal.pone.0043522). *PLOS ONE, 7*(9), e43522.
3. Huang, K., Chandak, P., Wang, Q., Havaldar, S., Vaid, A., Leskovec, J., Nadkarni, G. N., Glicksberg, B. S., Gehlenborg, N., & Zitnik, M. (2024). [A foundation model for clinician-centered drug repurposing](https://doi.org/10.1038/s41591-024-03233-x). *Nature Medicine, 30*, 3601-3613.
4. McNutt, A. T., Li, Y., Meli, R., Aggarwal, R., & Koes, D. R. (2025). [GNINA 1.3: the next increment in molecular docking with deep learning](https://doi.org/10.1186/s13321-025-00973-x). *Journal of Cheminformatics, 17*, 28.
5. Passaro, S., Corso, G., Wohlwend, J., Reveiz, M., Thaler, S., Somnath, V. R., Getz, N., Portnoi, T., Roy, J., Stark, H., Kwabi-Addo, D., Beaini, D., Jaakkola, T., & Barzilay, R. (2025). [Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction](https://doi.org/10.1101/2025.06.14.659707). *bioRxiv* (preprint).
6. Gastegger, M., Foster, A. E., Jiménez-Luna, J., Hempel, T., Lewis, S., Xie, Y., Sun, L., Zaporozhets, I., Frank, J. T., Chen, Y., et al. (2026). [BioEmu2: Scalable Emulation of Biomolecular Dynamics](https://arxiv.org/abs/2611.27924). *arXiv* preprint arXiv:2611.27924.
7. Salentin, S., Schreiber, S., Haupt, V. J., Adasme, M. F., & Schroeder, M. (2015). [PLIP: fully automated protein-ligand interaction profiler](https://doi.org/10.1093/nar/gkv315). *Nucleic Acids Research, 43*(W1), W443-W447.
8. Bouysset, C., & Fiorucci, S. (2021). [ProLIF: a library to encode molecular interactions as fingerprints](https://doi.org/10.1186/s13321-021-00548-6). *Journal of Cheminformatics, 13*, 72.
9. Ropp, P. J., Kaminsky, J. C., Yablonski, S., & Durrant, J. D. (2019). [Dimorphite-DL: an open-source program for enumerating the ionization states of drug-like small molecules](https://doi.org/10.1186/s13321-019-0336-9). *Journal of Cheminformatics, 11*, 14.
10. Dolinsky, T. J., Czodrowski, P., Li, H., Nielsen, J. E., Jensen, J. H., Klebe, G., & Baker, N. A. (2007). [PDB2PQR: expanding and upgrading automated preparation of biomolecular structures for molecular simulations](https://doi.org/10.1093/nar/gkm276). *Nucleic Acids Research, 35*(Web Server issue), W522-W525.
11. RCSB Protein Data Bank. [PDB 4HIQ: The Structure of V122I Mutant Transthyretin in Complex with AG10](https://www.rcsb.org/structure/4HIQ). DOI: [10.2210/pdb4HIQ/pdb](https://doi.org/10.2210/pdb4HIQ/pdb).
12. Trott, O., & Olson, A. J. (2010). [AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading](https://doi.org/10.1002/jcc.21334). *Journal of Computational Chemistry, 31*(2), 455-461.
13. Microsoft Research. [BioEmu2 documentation: Propagate structures through time](https://github.com/microsoft/bioemu2/blob/main/docs/propagation.md).
14. Bulawa, C. E., et al. (2012). [Tafamidis, a potent and selective transthyretin kinetic stabilizer that inhibits the amyloid cascade.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3386102/) *Proceedings of the National Academy of Sciences (PNAS), 109(24)*, 9629-9634