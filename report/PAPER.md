---
title: "How well can current methods predict the structure of a single-point protein mutant? A PDB-derived dataset and benchmark"
author: "Siddharth Goswami"
date: "December 2026"
---

# Abstract

Predicting how one amino-acid substitution changes a protein's three-dimensional
structure is a common need in protein engineering and in interpreting disease
variants. However, few benchmarks test this directly against experimental
structures. I built a dataset of X-ray structure pairs from the Protein Data Bank
(PDB) in which a wild-type protein and its mutant differ at exactly one residue.
After automatic quality control it contains 6,725 pairs from 2,194 proteins. On a
non-redundant subset of 100 pairs (one per protein), I benchmarked seven methods
that predict the mutant structure from the wild-type structure and the mutation:
naive substitution (PDBFixer), two specialised mutant builders (FASPR, EvoEF2),
comparative modelling (MODELLER), energy minimisation and molecular dynamics
(OpenMM), and AlphaFold 3. A single mutation usually changes the structure very
little (median CA RMSD 0.36 Å), so global scores such as RMSD and TM-score could
not separate the methods: returning the wild-type structure unchanged already
scored a median TM-score of 0.99. The useful signal is local. AlphaFold 3 placed
the mutated side chain most accurately (chi1 correct for
88% of residues, against 82% for
EvoEF2). Its advantage over EvoEF2 was only borderline significant, and it
disappeared on mutants released after AlphaFold 3's training cut-off. Methods
that rebuild or simulate the whole protein moved regions that the mutation did
not affect away from the experimental structure. The dataset, code and all
predictions are openly available.

# 1. Introduction

Most studies of protein mutations ask how a substitution changes stability or
function. Underneath both questions lies a structural one: where do the atoms go
after the mutation? If the mutant structure can be predicted accurately, it can
be used to reason about the mutation's effect, or as input for stability
predictors and docking.

Many tools can build a mutant model. The simplest replace the side chain and
leave everything else untouched. Side-chain packers and energy-based tools such
as FoldX, Rosetta and EvoEF2 choose the new side chain's conformation and adjust
its neighbours. General structure-prediction methods, MODELLER (comparative
modelling) and, more recently, AlphaFold 3, can rebuild the whole protein from
its sequence and a template. Molecular dynamics (MD) can let the structure relax
around the new residue.

To compare these approaches fairly, we need cases where both the wild-type and
the mutant structures have been solved experimentally, so the prediction can be
checked against a real answer. The PDB contains thousands of such pairs, but
they are scattered across entries and not labelled as pairs.

This work has two parts:

1. **A dataset** of wild-type / single-mutant X-ray structure pairs from the
   whole PDB, built with documented, reproducible filters.
2. **A benchmark** of seven methods on a non-redundant subset. Every method gets
   the wild-type structure and the mutation, and its prediction is scored against
   the experimental mutant using global, local and side-chain metrics.

A recurring theme is the choice of a fair point of comparison. Because a single
mutation changes so little, "returning the wild type" is already a strong answer,
and every method must be judged against it.

# 2. Methods

## 2.1 Data source

All data come from one frozen copy of the PDB: the RCSB archive snapshot of
1 January 2026 (AWS Open Data). From it I used the chain sequence file
(`pdb_seqres.txt`), the entry index (method and resolution) and the mmCIF
coordinate files.

## 2.2 Finding single-substitution pairs

I kept protein chains from X-ray structures with resolution 2.5 Å or better,
50-400 residues long and made only of the 20 standard amino acids. Identical
sequences were merged, leaving 71,170 unique sequences. I then searched for all
pairs of equal-length sequences that differ at exactly one position. If two
sequences differ at only one position, then either their first halves or their
second halves must be identical. Grouping sequences by each half and comparing
only within a group finds every such pair without an all-against-all search.
This step found 14,833 candidate pairs.

## 2.3 Wild-type assignment and quality control

To decide which structure is the wild type, I used the depositors' annotation of
differences from the reference UniProt sequence (`_struct_ref_seq_dif` in
mmCIF). A pair was kept only if one entry labels the position an *engineered
mutation* whose reference residue matches the other entry, and the other entry
has no annotation there. Both structures then had to pass these checks: R-free
0.30 or lower; at least 90% of residues modelled; the mutated residue and five
neighbours on each side modelled, with a complete side chain at the site; and
coordinates matching the sequence. The most common reasons for removal were
missing or ambiguous annotation (6,238 pairs, for example two mutants of the same
protein) and incomplete models. The final dataset has **6,725 pairs**.

## 2.4 Benchmark subset

For the benchmark I required a single protein chain in both entries (so the chain
can be modelled alone), length 300 residues or less (to keep MD affordable) and
at most one pair per protein (UniProt), and then drew 100 pairs at random with a
fixed seed. The one-per-protein rule matters: in the full dataset,
staphylococcal nuclease and T4 lysozyme alone contribute 442 pairs. Each chain
was cleaned (waters, ligands and hydrogens removed; first alternate conformation
kept) and renumbered by sequence position, so residue *i* is the same residue in
the wild type, the experimental mutant and every prediction. 34 of the 100 pairs
have a second, independent crystal structure of the same mutant, which I used to
measure how closely two experiments agree.

## 2.5 Methods benchmarked

All methods receive the cleaned wild-type structure and the mutation. None sees
the experimental mutant.

* **PDBFixer 1.12** (naive baseline): replaces the side chain with an
  ideal-geometry template, without optimisation.
* **FASPR**: places the new side chain in the best rotamer from the Dunbrack 2010
  library; all other atoms are kept.
* **EvoEF2 BuildMutant**: mutates the residue and re-optimises it and its
  neighbouring side chains with a physics- and knowledge-based energy function
  (similar in spirit to FoldX BuildModel). The backbone is fixed.
* **MODELLER 10.9**: standard comparative modelling with the wild type as the
  template and the mutant sequence as the target. Five models are built and the
  one with the lowest DOPE score is kept.
* **OpenMM energy minimisation**: the PDBFixer model is minimised for up to
  1,000 steps with the AMBER ff99SB-ILDN force field and the OBC implicit-solvent
  model.
* **OpenMM molecular dynamics**: after minimisation, 20 ps of equilibration with
  weak backbone restraints, then 100 ps of free simulation at 300 K (4 fs time
  step with hydrogen-mass repartitioning). The prediction is the snapshot closest
  to the average structure, briefly minimised. These simulations ran on GitHub
  Actions CPU runners.
* **AlphaFold 3**, through the AlphaFold Server: the mutant sequence plus the
  wild-type structure as a custom template. The server's own template search was
  limited to structures released before the mutant was first deposited, so the
  answer could not be copied from a template.

Two reference rows are reported but are not predictors: the **unchanged wild
type** and, where available, the **second experimental structure**.

## 2.6 Metrics and statistics

Predictions are compared with the experimental mutant over residues present in
both:

* **Global CA RMSD** after superposing the whole chain, and **TM-score**
  (TM-align).
* **Local RMSD**: all heavy atoms of residues within 8 Å of the mutated side
  chain, after superposing only this region's backbone. For the mutated residue
  only backbone and CB atoms count here, so every method is scored on the same
  atoms.
* **Mutated side-chain RMSD**, allowing symmetric atoms (such as the two oxygens
  of Asp) to swap.
* **chi1 accuracy**: the first side-chain dihedral angle is within 40° of the
  experimental value; **chi1+chi2 accuracy** requires both.

Methods are compared on the same pairs. I report medians and means with 95%
bootstrap confidence intervals, test for any difference with the Friedman test
and compare pairs of methods with the Wilcoxon signed-rank test with Holm
correction. These tests suit the strongly skewed error distributions.

# 3. Results

## 3.1 The dataset

![Figure 1. The full dataset (6,725 pairs): (a) chain length, (b) resolution, (c) CA RMSD between wild type and mutant, (d) release year of the mutant structure.](figures/fig1_dataset_overview.png)

The 6,725 pairs cover 2,194 proteins, with median chain length 215 and median
resolution 1.6 Å (wild type) and 1.8 Å (mutant) (Figure 1). Mutations to alanine
make up 29% of pairs, reflecting the popularity of alanine scanning. Half of the
substitutions (51%) replace a residue with a smaller one, and in 41% of pairs a
ligand lies within 5 Å of the site.

A single mutation usually changes the structure very little. The median global
CA RMSD between wild type and mutant is **0.36 Å**, and 88% of pairs differ by
less than 1 Å. For comparison, two independent structures of the same mutant
differ by a median of 0.27 Å. Most of the measured wild-type-to-mutant difference
is therefore ordinary experimental variation, not an effect of the mutation. In
the benchmark set, 59% of mutated sites are buried (relative solvent
accessibility below 20%).

## 3.2 Benchmark: global and local accuracy

Table 1. Accuracy of each method on the benchmark pairs.

| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.70 | - | - | - |
| Naive substitution (PDBFixer) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.72 | 1.12 / 1.47 | 71% [60-81] (n=72) | 53% [41-66] (n=59) |
| FASPR (side-chain packing) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.72 | 0.95 / 1.35 | 74% [64-83] (n=72) | 59% [47-71] (n=59) |
| EvoEF2 (BuildMutant) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.67 / 0.80 | 0.80 / 1.20 | 82% [74-90] (n=72) | 59% [47-71] (n=59) |
| MODELLER (comparative modelling) | 100 | 0.45 / 0.68 | 0.992 / 0.981 | 0.87 / 0.94 | 1.27 / 1.54 | 71% [60-81] (n=72) | 36% [24-47] (n=59) |
| OpenMM energy minimisation | 100 | 0.44 / 0.56 | 0.990 / 0.985 | 0.71 / 0.82 | 1.12 / 1.37 | 72% [61-83] (n=72) | 51% [37-63] (n=59) |
| AlphaFold 3 (AlphaFold Server) | 100 | 0.48 / 0.88 | 0.992 / 0.981 | 0.79 / 1.00 | 0.61 / 1.03 | 88% [79-94] (n=72) | 76% [64-86] (n=59) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].


Table 2. Molecular dynamics compared with the other methods on the pairs for which the simulation has finished.

| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 95 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.70 | - | - | - |
| Naive substitution (PDBFixer) | 95 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.72 | 1.13 / 1.51 | 71% [59-81] (n=69) | 53% [40-67] (n=57) |
| FASPR (side-chain packing) | 95 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.72 | 0.98 / 1.40 | 72% [61-83] (n=69) | 58% [46-70] (n=57) |
| EvoEF2 (BuildMutant) | 95 | 0.35 / 0.46 | 0.993 / 0.988 | 0.68 / 0.80 | 0.81 / 1.24 | 81% [71-90] (n=69) | 58% [46-70] (n=57) |
| MODELLER (comparative modelling) | 95 | 0.43 / 0.68 | 0.993 / 0.981 | 0.87 / 0.95 | 1.32 / 1.56 | 70% [58-80] (n=69) | 35% [23-47] (n=57) |
| OpenMM energy minimisation | 95 | 0.44 / 0.55 | 0.990 / 0.985 | 0.72 / 0.81 | 1.17 / 1.40 | 72% [62-83] (n=69) | 51% [39-63] (n=57) |
| AlphaFold 3 (AlphaFold Server) | 95 | 0.48 / 0.89 | 0.993 / 0.981 | 0.79 / 1.01 | 0.62 / 1.07 | 87% [78-94] (n=69) | 75% [63-86] (n=57) |
| OpenMM molecular dynamics | 95 | 1.22 / 1.37 | 0.947 / 0.936 | 1.27 / 1.38 | 1.41 / 1.66 | 68% [57-78] (n=69) | 49% [37-61] (n=57) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].


PDBFixer, FASPR and EvoEF2 never move the backbone, so their global RMSD and
TM-score are identical to those of the unchanged wild type on all 100 pairs
(Table 1). The median TM-score is 0.99 whatever these methods do, so global scores
cannot rank them. The methods that rebuild or relax the whole protein did worse
than the wild type: AlphaFold 3 had a higher global CA RMSD than the wild type on
64 of 100 pairs, MODELLER on
83 and energy minimisation on
96. MD moved furthest, with a median global CA RMSD
of 1.22 Å; during the 100 ps simulation the
backbone drifted a median 1.36 Å from its starting position.

The local RMSD around the mutation tells the same story. No method placed the
neighbourhood of the mutation closer to the experiment than the unchanged wild
type on most pairs. Even EvoEF2, which only re-optimises nearby side chains, was
worse than the wild type on 56 pairs and better on
12.

![Figure 2. Distributions of global CA RMSD, local RMSD and mutated side-chain RMSD on the 100 benchmark pairs.](figures/fig3_rmsd_by_method.png)

## 3.3 Benchmark: the mutated side chain

The mutated side chain is the part of the structure that really changes, and
here the methods differ (Figures 2 and 3). AlphaFold 3 was most accurate: median
side-chain RMSD 0.61 Å, chi1 correct for
88% and chi1+chi2 for 76% of
residues. It was clearly better than the naive substitution (Holm-corrected
p = 7.1e-06), FASPR
(p = 0.013) and MODELLER
(p = 5.7e-06). Against EvoEF2, the best
specialised tool (median 0.80 Å, chi1
82%), the difference was only borderline
(p = 0.046). MODELLER had the least accurate side
chains of the predictors (chi1+chi2 correct for 36%).
Energy minimisation barely changed the naive side chains (chi1
72% against 71%), because it
only moves atoms to the nearest energy minimum and cannot jump to a different
rotamer. MD did about as well as the naive model it started from (chi1
68%).

![Figure 3. Fraction of mutated residues with chi1 (blue) and chi1+chi2 (orange) within 40° of the experiment, with 95% bootstrap confidence intervals.](figures/fig4_chi_accuracy.png)

Two further observations help interpret these numbers. First, on the 34 pairs
with a second experimental structure, the two experiments agree on chi1 for 88%
of mutated residues. AlphaFold 3 and EvoEF2 both reach 85% on these pairs, close
to this level, but their side-chain RMSDs are more than twice the experimental
0.34 Å. Second, all methods were more accurate at buried sites than at exposed
ones, where side chains are mobile and often shaped by crystal contacts.

## 3.4 AlphaFold 3 and its training data

AlphaFold 3 was trained on PDB structures released up to 30 September 2021, and
87 of the 100 benchmark mutants are older. On the 13 newer mutants, AlphaFold 3
and EvoEF2 both got chi1 right for 7 of 10 residues, and AlphaFold 3's side-chain
advantage disappeared. Thirteen pairs are too few for a firm conclusion, but this
suggests that part of AlphaFold 3's lead may come from having seen these
proteins, or very similar ones, during training.

# 4. Discussion

**What a mutant-structure predictor should do.** Because one substitution
changes so little, a good prediction keeps the wild-type structure and changes
only what the mutation affects. The fixed-backbone tools do exactly this and
therefore never lose accuracy away from the site. The methods that rebuild or
simulate the whole protein, MODELLER, minimisation, MD and, to a lesser degree,
AlphaFold 3, all introduced small errors in regions the mutation did not touch.
A practical approach would combine the two: keep the experimental wild-type
backbone and take only the side chains near the mutation from the most accurate
method.

**Why MD did poorly here.** The result does not mean MD is useless for
mutations. A 100 ps simulation of an isolated chain in implicit solvent removes
the crystal environment and lets the protein relax toward the force field's
preferred shape, so any single snapshot moves away from the crystal structure.
MD is better suited to studying flexibility, or to estimating stability changes
by averaging over many snapshots, than to predicting one crystal structure.

**How to evaluate.** Global RMSD and TM-score were nearly identical for most
methods and for the unchanged wild type. Reporting only global scores would make
every method look excellent. Local and side-chain metrics, compared against the
wild type and against a second experimental structure, give a more honest
picture.

**Limitations.** (i) All methods modelled a single chain, while the experiments
were crystals with neighbours, ligands and water; some differences cannot be
predicted by any method here. (ii) With 100 pairs, several differences were not
significant after correction for multiple comparisons. (iii) Only entries with
one protein chain were benchmarked, so interface mutations are not tested.
(iv) The MD protocol was short (100 ps) because of the CPU budget. (v) FoldX and
Rosetta need separate licences and were not run; EvoEF2 represents this family.
(vi) AlphaFold 3 may have seen most benchmark mutants during training.

# 5. Conclusion

I built a reproducible dataset of 6,725 wild-type / single-mutant structure pairs
from the PDB and used a non-redundant 100-pair subset to benchmark seven methods.
A point mutation rarely changes the overall structure, so the main task is to
place the new side chain correctly. AlphaFold 3, given the wild-type structure as
a template, did this best, followed closely by the energy-based EvoEF2. Methods
that rebuild or simulate the whole protein added errors elsewhere. Future
benchmarks should use local metrics and compare against the unchanged wild type.

# Code and data availability

Code: <https://github.com/letscodehere/mutant-structure-benchmark>. Every number
in this paper is produced by the scripts in the repository, and all thresholds are
in `mutbench/config.py`. Data (dataset tables, cleaned structures, all
predictions and scores): *DOI to be added after upload (see `docs/ZENODO.md`).*

# Use of AI tools

I used an AI coding assistant (Claude) to help write and debug the code and to
draft parts of the text. I checked the design decisions, inspected the outputs
and made sure that every reported number comes from the result files.

# References

1. Berman HM et al. The Protein Data Bank. *Nucleic Acids Res* 2000;28:235-242.
2. Abramson J et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature* 2024;630:493-500.
3. Sali A, Blundell TL. Comparative protein modelling by satisfaction of spatial restraints. *J Mol Biol* 1993;234:779-815.
4. Shen MY, Sali A. Statistical potential for assessment and prediction of protein structures. *Protein Sci* 2006;15:2507-2524.
5. Eastman P et al. OpenMM 8: molecular dynamics simulation with machine learning potentials. *J Phys Chem B* 2024;128:109-116.
6. Huang X, Pearce R, Zhang Y. FASPR: an open-source tool for fast and accurate protein side-chain packing. *Bioinformatics* 2020;36:3758-3765.
7. Huang X, Pearce R, Zhang Y. EvoEF2: accurate and fast energy function for computational protein design. *Bioinformatics* 2020;36:1135-1142.
8. Zhang Y, Skolnick J. TM-align: a protein structure alignment algorithm based on the TM-score. *Nucleic Acids Res* 2005;33:2302-2309.
9. Lindorff-Larsen K et al. Improved side-chain torsion potentials for the Amber ff99SB protein force field. *Proteins* 2010;78:1950-1958.
10. Onufriev A, Bashford D, Case DA. Exploring protein native states and large-scale conformational changes with a modified generalized Born model. *Proteins* 2004;55:383-394.
11. Shapovalov MV, Dunbrack RL. A smoothed backbone-dependent rotamer library for proteins derived from adaptive kernel density estimates and regressions. *Structure* 2011;19:844-858.
