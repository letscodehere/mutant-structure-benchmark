---
title: "Predicting the structure of single-point protein mutants: a PDB-wide dataset and a benchmark of seven methods, with an analysis of what molecular dynamics adds"
author: "Siddharth Goswami"
date: "December 2026"
---

# Summary

I built a dataset of protein structure pairs from the Protein Data Bank (PDB) in
which a wild-type protein and a mutant differ by exactly one amino acid. After
quality control the dataset has **6,725 pairs from 2,194 different proteins**.
From it I selected a non-redundant benchmark set of **100 pairs (one per
protein)** and asked several methods to predict the mutant structure from the
wild-type structure plus the mutation: a naive substitution baseline (PDBFixer),
two specialised mutant-building tools (FASPR and EvoEF2), MODELLER, OpenMM energy
minimisation, OpenMM molecular dynamics, and AlphaFold 3.

The main findings are:

1. **A single mutation rarely changes the overall structure.** The median CA
   RMSD between wild type and mutant is 0.36 Å, only a little more than the
   difference between two independent crystal structures of the *same*
   mutant (0.27 Å).
2. **Global scores cannot tell the methods apart.** Every method that keeps the
   wild-type backbone gets exactly the same global RMSD and TM-score as simply
   returning the wild-type structure. The useful comparison is local: the
   mutated side chain and its neighbours.
3. **AlphaFold 3 placed the mutated side chain best.** It got the chi1 angle
   right for 88% of mutated residues, against
   82% for the best specialised tool (EvoEF2) and
   71% for the naive baseline. However, its lead over
   EvoEF2 was not statistically significant after correction for multiple
   comparisons, and on the 13
   mutants released after AlphaFold 3's training data cut-off, it was no
   better than EvoEF2. Part of its advantage may come from having seen
   these proteins during training.
4. **Methods that move the whole structure made the rest of the protein
   worse.** AlphaFold 3, MODELLER and molecular dynamics all ended further
   from the experimental mutant than the unchanged wild type on most pairs,
   because they change regions that the mutation did not affect.
5. **Molecular dynamics is not a structure predictor, but it shows where the
   structure is likely to change.** As a predictor of crystal coordinates MD was
   the least accurate method. Its residue-by-residue motion, however, agreed
   with crystallographic mobility (B-factors) in
   98 of 100 proteins and picked out the
   residues that really differ between the wild-type and mutant crystals
   (ROC AUC 0.70), as well as the experimental B-factors
   did. MD was also the only physics-based method that could move a side chain
   out of a wrong starting rotamer.

![Figure 1. Workflow of the project. Part 1 builds the dataset from a frozen PDB snapshot (Sections 1-2); Part 2 benchmarks seven methods on a non-redundant subset (Sections 3-4).](figures/fig0_workflow.png)



# 1. Dataset construction

## 1.1 Data collection

All data come from one frozen copy of the PDB: the RCSB "PDB archive snapshot"
of **1 January 2026** (hosted on AWS Open Data). Using a dated snapshot means
anyone re-running the code gets exactly the same dataset. I used three files from
it: `pdb_seqres.txt` (the amino-acid sequence of every chain), `entries.idx`
(experimental method and resolution of every entry), and the mmCIF coordinate
file of each entry that was needed.

## 1.2 Finding pairs that differ at exactly one residue

I kept protein chains that are:

* from X-ray crystallography with resolution 2.5 Å or better,
* 50 to 400 residues long,
* made only of the 20 standard amino acids.

Identical sequences were merged (the same protein is often deposited many times),
leaving 71,170 unique sequences. I then searched for every pair of sequences that
have the same length and differ at exactly one position. Comparing all pairs
directly would take billions of comparisons, so I used a simple trick: if two
sequences differ at only one position, then either their first halves or their
second halves must be identical. Grouping sequences by each half and comparing
only within groups finds every such pair in a few seconds. This gave **14,833
candidate pairs**. For each sequence I used its best-resolution entry.

## 1.3 Deciding which structure is the wild type

Knowing that two structures differ at one position does not tell you which one is
the wild type. I used the depositors' own annotation: mmCIF files list
differences from the reference (UniProt) sequence in `_struct_ref_seq_dif`,
labelled for example "engineered mutation". A pair was kept only if one entry
marks the position as an *engineered mutation* whose reference residue equals the
residue in the other entry, and the other entry has no annotation at that
position. Pairs where both entries are variants (for example two different mutants
of the same protein) or where the annotation was missing or inconsistent were
removed. About a quarter of the wild types (25%) carry other engineered
changes elsewhere, such as a cysteine-free background. This is fine, because the
mutant carries the same changes, so the pair still differs at exactly one residue.

## 1.4 Quality control

Both structures of a pair had to pass all of these checks:

* R-free 0.30 or lower (when reported);
* at least 90% of the sequence has coordinates;
* the mutated residue and 5 residues on each side are modelled, and the mutated
  residue has a complete side chain;
* the residue in the coordinates matches the sequence.

Table 1 shows how many pairs each step removed.

Table 1. Number of chains, sequences or pairs remaining after each step.

| Step | Remaining |
|---|---:|
| All chains in the PDB | 1,073,785 |
| Protein chains | 1,013,224 |
| ... from X-ray structures | 579,450 |
| ... resolution <= 2.5 A | 363,354 |
| ... length 50-400 residues | 279,101 |
| ... standard amino acids only | 277,442 |
| Unique sequences (identical chains merged) | 71,170 |
| **Sequence pairs differing at exactly one position** | 14,833 |
| Pairs after removing: mutation not annotated in either entry | 13,938 |
| Pairs after removing: both entries are variants at this site | 10,221 |
| Pairs after removing: annotation does not match an engineered mutation | 8,595 |
| Pairs after removing: R-free above 0.30 | 8,480 |
| Pairs after removing: fewer than 90% of residues modelled | 7,264 |
| Pairs after removing: mutation site not modelled | 7,055 |
| Pairs after removing: residue in coordinates does not match sequence | 7,052 |
| Pairs after removing: site or its neighbours incomplete | 6,725 |
| **Full dataset (all checks passed)** | 6,725 |
| Benchmark pool: single protein chain in both entries | 2,791 |
| Benchmark pool: length <= 300 | 2,105 |
| Benchmark pool: one pair per protein (UniProt) | 555 |
| **Benchmark set (random sample)** | 100 |

The **full dataset** (6,725 pairs) is in `data/processed/dataset_all_pairs.csv`.

## 1.5 Benchmark subset

Running all methods on 6,725 pairs is not possible (molecular dynamics alone would
take months on a CPU), so I selected a smaller benchmark set:

* both entries contain a single protein chain, so the chain can be modelled on
  its own without missing partner chains;
* length 300 residues or less, to keep molecular dynamics affordable;
* **at most one pair per protein** (UniProt accession). Without this, a few
  heavily studied proteins would dominate. For example, staphylococcal nuclease
  has 244 pairs and T4 lysozyme 198 in the full dataset.
* finally, 100 pairs were drawn at random (fixed seed 2027) from the 555 that
  remained.

The selection never looked at how different the two structures are, so it is
not biased toward easy or hard cases. For every pair the chain was cleaned (waters,
ligands and hydrogens removed, first alternate conformation kept, selenomethionine
converted to methionine) and renumbered by sequence position. Residue *i* is
therefore the same residue in the wild type, the experimental mutant and every
prediction, so no sequence alignment is needed during evaluation.

# 2. Dataset analysis

Table 2. Composition and structural characteristics of the dataset.

| | Full dataset | Benchmark set |
|---|---:|---:|
| Pairs | 6,725 | 100 |
| Different proteins (UniProt) | 2,194 | 100 |
| Median chain length (residues) | 215 | 199 |
| Median resolution, wild type (A) | 1.60 | 1.50 |
| Median resolution, mutant (A) | 1.80 | 1.70 |
| Mutations to alanine | 29% | 20% |
| Mutations to a smaller residue | 51% | 47% |
| Mutations to a larger residue | 25% | 20% |
| Hydrophobic to polar/charged | 14% | 13% |
| Ligand within 5 A of the site | 41% | 48% |
| Median CA RMSD wild type vs mutant (A) | 0.36 | 0.35 |
| Pairs with CA RMSD below 1 A | 88% | 94% |

![Figure 2. Overview of the full dataset: (a) chain length, (b) resolution, (c) CA RMSD between wild type and mutant, (d) release year of the mutant structure.](figures/fig1_dataset_overview.png)

**Size and redundancy.** The 6,725 pairs come from 2,194 proteins, but the
distribution is uneven: the five most common proteins (staphylococcal nuclease,
T4 lysozyme, hen egg-white lysozyme, the SARS-CoV-2 polyprotein (P0DTD1, the
entry for the main protease) and a diphthine synthase) contribute 736 pairs. This
is why the benchmark uses one pair per protein.

**Composition.** Mutations to alanine are by far the most common (29% of
pairs), reflecting the popularity of alanine scanning. About half of the
substitutions (51%) replace a residue with a smaller one and a quarter (25%) with
a larger one (Figure 3). In 41% of pairs a ligand sits within 5 Å of the mutated
residue, often because the mutation was made to study an active site.

![Figure 3. Wild-type to mutant substitutions in the full dataset (colour = log10 of the count).](figures/fig2_substitution_matrix.png)

**Structural characteristics.** A single mutation usually changes the structure
very little. The median global CA RMSD between wild type and mutant is
**0.36 Å** (interquartile range 0.21-0.64 Å), and 88% of pairs differ by less than
1 Å. The median movement of the mutated residue's CA atom is 0.33 Å. A small
number of pairs (258, or 3.8%) differ by more than 2 Å. These are mostly cases
where the two crystals capture different conformations of a flexible protein,
not changes caused by the mutation itself.

**Benchmark set.** The 100 benchmark pairs have a median length of 199 residues
and median resolutions of 1.50 Å (wild type) and 1.70 Å (mutant). 59% of the mutated
sites are buried (relative solvent accessibility below 20%). By secondary structure,
44 sites are in coil, 30 in strands and 26 in helices. 34 pairs have a second,
independent experimental structure of the same mutant. I use these as a
reference for how closely two experiments agree.

# 3. Benchmarking methodology

## 3.1 Task and inputs

Every method receives the **cleaned wild-type structure** and the **mutation**
(position and new amino acid), and must output a full-atom structure of the
mutant. No method ever sees the experimental mutant structure.

## 3.2 Methods

Table 3. Methods benchmarked. All receive the wild-type structure and the mutation.

| Method | Type | What it changes | Extra input / settings |
|---|---|---|---|
| Wild type, unchanged | reference | nothing | - |
| PDBFixer 1.12 | naive substitution (baseline) | new side chain from an ideal template | none |
| FASPR | specialised: side-chain packing | mutated side chain only | Dunbrack 2010 rotamer library |
| EvoEF2 BuildMutant | specialised: energy-based mutant builder | mutated and neighbouring side chains | 10 optimisation rounds |
| MODELLER 10.9 | general: comparative modelling | whole model rebuilt from the wild-type template | 5 models, lowest DOPE score kept |
| OpenMM 8.6 minimisation | molecular mechanics | all atoms, to the nearest energy minimum | AMBER ff99SB-ILDN, OBC implicit water |
| OpenMM 8.6 molecular dynamics | molecular dynamics | all atoms, 120 ps at 300 K | AMBER ff99SB-ILDN, OBC, 4 fs steps |
| AlphaFold 3 | general: deep learning | whole structure predicted | mutant sequence + wild-type template, AlphaFold Server |
| Second experimental structure | reference | - | independent crystal structure of the same mutant (34 pairs) |

Notes on the less obvious choices:

* **PDBFixer** simply removes the old side chain and attaches the new one from a
  template with ideal geometry, without any optimisation. Any useful method should
  beat it.
* **FASPR** and **EvoEF2** are specialised, freely available tools. FASPR picks
  the best rotamer for the new side chain from a rotamer library; EvoEF2 (similar
  in spirit to FoldX BuildModel) also re-optimises the neighbouring side chains with
  an energy function. Both keep the backbone fixed.
* **MODELLER** is used the standard way: comparative modelling with the wild type
  as the template and the mutant sequence as the target. It builds 5 models and I
  keep the one with the lowest DOPE score.
* **OpenMM energy minimisation** starts from the PDBFixer model and relaxes all
  atoms for up to 1,000 steps (AMBER ff99SB-ILDN force field with the OBC
  implicit water model).
* **OpenMM molecular dynamics** starts the same way, then simulates the protein at
  300 K: 20 ps with the backbone gently held in place, then 100 ps of free
  simulation. The prediction is the snapshot closest to the average structure of
  the free run, briefly minimised. The simulations ran on GitHub Actions servers,
  using the workflow in the repository.
* **AlphaFold 3** was run through the official AlphaFold Server, because the model
  weights are only released on request and need a GPU. Each job gets the mutant
  sequence plus the wild-type crystal structure as a template. The server's own
  template search is limited to structures released before the mutant was first
  deposited, so AlphaFold 3 cannot copy the answer.
* Two **reference rows** that are not predictors: "wild type, unchanged" (shows
  how close the input already is to the answer) and "second experimental structure"
  (an independent crystal structure of the same mutant, which shows how closely two
  experiments agree and is a realistic best possible score).

## 3.3 Evaluation metrics

All metrics compare the prediction with the experimental mutant structure, using
only residues present in both.

Table 4. Evaluation metrics.

| Metric | What it measures | Good value |
|---|---|---|
| Global CA RMSD | average distance between matching CA atoms after optimal superposition of the whole chain | low (A) |
| TM-score (TM-align) | overall fold similarity, from 0 to 1, less sensitive to small local errors | close to 1 |
| Local RMSD | all heavy atoms of the residues within 8 A of the mutated side chain, after superposing only this region's backbone. For the mutated residue only backbone and CB atoms are counted, so every method is scored on the same atoms | low (A) |
| Mutated side-chain RMSD | side-chain atoms of the mutated residue (CB onwards) in the local superposition; symmetric atoms such as the two oxygens of Asp may swap | low (A) |
| chi1 correct | the first side-chain dihedral angle of the mutated residue is within 40 degrees of the experiment (the usual threshold) | high (%) |
| chi1+chi2 correct | the first two side-chain angles are both within 40 degrees | high (%) |

## 3.4 Statistics

All methods are compared on the same pairs. For each metric I report the median
and the mean, with a 95% confidence interval from bootstrapping the pairs (2,000
resamples). To test whether methods differ I used the Friedman test (a
non-parametric test for several methods measured on the same pairs) and then the
Wilcoxon signed-rank test for each pair of methods, with Holm correction for
multiple comparisons. These tests make no assumption about the shape of the
error distributions, which are strongly skewed.

# 4. Benchmarking results

## 4.1 Overall comparison

Table 5. Accuracy of each method on the benchmark pairs.

| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.70 | - | - | - |
| Naive substitution (PDBFixer) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.72 | 1.12 / 1.47 | 71% [60-81] (n=72) | 53% [41-66] (n=59) |
| FASPR (side-chain packing) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.61 / 0.72 | 0.95 / 1.35 | 74% [64-83] (n=72) | 59% [47-71] (n=59) |
| EvoEF2 (BuildMutant) | 100 | 0.35 / 0.46 | 0.993 / 0.988 | 0.67 / 0.80 | 0.80 / 1.20 | 82% [74-90] (n=72) | 59% [47-71] (n=59) |
| MODELLER (comparative modelling) | 100 | 0.45 / 0.68 | 0.992 / 0.981 | 0.87 / 0.94 | 1.27 / 1.54 | 71% [60-81] (n=72) | 36% [24-47] (n=59) |
| OpenMM energy minimisation | 100 | 0.44 / 0.56 | 0.990 / 0.985 | 0.71 / 0.82 | 1.12 / 1.37 | 72% [61-83] (n=72) | 51% [37-63] (n=59) |
| OpenMM molecular dynamics | 100 | 1.23 / 1.38 | 0.947 / 0.936 | 1.29 / 1.40 | 1.41 / 1.70 | 68% [57-79] (n=72) | 49% [36-63] (n=59) |
| AlphaFold 3 (AlphaFold Server) | 100 | 0.48 / 0.88 | 0.992 / 0.981 | 0.79 / 1.00 | 0.61 / 1.03 | 88% [79-94] (n=72) | 76% [66-86] (n=59) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].


![Figure 4. Distribution of the three RMSD metrics on the 100 benchmark pairs (box = interquartile range, line = median, dots = individual pairs).](figures/fig3_rmsd_by_method.png)

**Global structure.** PDBFixer, FASPR and EvoEF2 never move the backbone, so
their global CA RMSD and TM-score are *identical* to those of the unchanged wild
type on all 100 pairs. These scores are therefore not informative for comparing
methods: the median TM-score is above 0.99 even when nothing is predicted.
The methods that rebuild the whole structure were worse than doing nothing:
AlphaFold 3 had a higher global CA RMSD than the unchanged wild type on 64 of 100
pairs (median 0.48 Å against
0.35 Å), and MODELLER on 83.

**Local structure around the mutation.** The local RMSD (all atoms of residues
within 8 Å of the mutation) shows the same pattern. No method placed the
neighbourhood closer to the experimental mutant than the unchanged wild type on
most pairs.
Methods that change more atoms tend to score worse: EvoEF2 repacks the
neighbouring side chains and is worse than the wild type on 56 of 100 pairs and
better on 12 (Table 6). AlphaFold 3 was worse than the wild type on
77 pairs, OpenMM energy minimisation on
88 and MODELLER on 95.

Table 6. Number of pairs (out of 100) where a method is closer to the experimental mutant than the unchanged wild type (difference above 0.01 A); the remaining pairs are ties.

| Method | Global CA RMSD: better / worse than wild type | Local RMSD: better / worse than wild type |
|---|---:|---:|
| Naive substitution (PDBFixer) | 0 / 0 | 0 / 5 |
| FASPR (side-chain packing) | 0 / 0 | 0 / 4 |
| EvoEF2 (BuildMutant) | 0 / 0 | 12 / 56 |
| MODELLER (comparative modelling) | 3 / 83 | 5 / 95 |
| OpenMM energy minimisation | 3 / 96 | 7 / 88 |
| OpenMM molecular dynamics | 1 / 99 | 3 / 97 |
| AlphaFold 3 (AlphaFold Server) | 26 / 64 | 21 / 77 |

## 4.2 The mutated side chain

This is the part of the structure that really changes, and here the methods
differ (Figure 5).

![Figure 5. Fraction of mutated residues whose chi1 (blue) and both chi1 and chi2 (orange) side-chain angles are within 40 degrees of the experimental structure. Error bars: 95% bootstrap confidence intervals.](figures/fig4_chi_accuracy.png)

* **AlphaFold 3** gave the most accurate mutated side chains (median
  side-chain RMSD 0.61 Å, chi1 correct for
  88%, chi1 and chi2 both correct for
  76%). Its side-chain RMSD was clearly lower than that
  of the naive substitution (Wilcoxon, Holm-corrected p = 9.7e-06),
  FASPR (p = 0.018) and MODELLER
  (p = 7.6e-06). Against EvoEF2 the difference is
  smaller and not significant after correction (p = 0.059).
* **EvoEF2** was the best of the specialised tools (median side-chain RMSD
  0.80 Å, chi1 correct for 82%).
  It beat the naive PDBFixer substitution on most pairs, but after correcting
  for the many comparisons between methods this is not statistically
  significant (p = 0.065); the same holds against
  MODELLER (p = 0.081).
* **FASPR** was in between (median 0.95 Å). Its
  differences from EvoEF2 and from PDBFixer were not statistically significant
  on 100 pairs.
* **MODELLER** got chi1 and chi2 both right less often than any other method
  (median side-chain RMSD 1.27 Å; chi1 and chi2 both
  correct in only 36% of cases).
* **OpenMM energy minimisation** hardly improved the naive PDBFixer side chains
  (median 1.12 Å against
  1.12 Å; chi1 correct for
  72% against 71%).
  Minimisation only moves atoms "downhill" to the nearest energy minimum, so a
  side chain that starts in the wrong rotamer stays in it. Minimisation also
  shifted the whole structure slightly (global CA RMSD worse than the wild type
  on 96 of 100 pairs), because the force field's
  ideal structure differs slightly from the crystal structure.
* **OpenMM molecular dynamics** is discussed in Section 4.5, together with the
  extra analyses of what it adds.

The naive substitution already gets chi1 right in 71% of
cases. This is because many mutations go to small residues (Ala, Gly, Ser) or keep
a similar shape (for example Asp to Asn), where the template orientation is
already close to correct.

## 4.3 How good is "good"? Comparison with a second experiment

Table 7. The 34 pairs that have a second experimental structure of the mutant. The last row compares the two experiments with each other.

| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) | chi1 correct | chi1+chi2 correct |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wild type, unchanged (reference) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.61 / 0.81 | - | - | - |
| Naive substitution (PDBFixer) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.61 / 0.83 | 1.11 / 1.55 | 77% [58-92] (n=26) | 52% [33-76] (n=21) |
| FASPR (side-chain packing) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.61 / 0.83 | 1.12 / 1.38 | 69% [50-85] (n=26) | 52% [33-71] (n=21) |
| EvoEF2 (BuildMutant) | 34 | 0.37 / 0.48 | 0.994 / 0.989 | 0.65 / 0.86 | 0.81 / 1.20 | 85% [69-96] (n=26) | 62% [38-81] (n=21) |
| MODELLER (comparative modelling) | 34 | 0.54 / 0.66 | 0.992 / 0.986 | 0.83 / 1.05 | 1.43 / 1.75 | 65% [46-85] (n=26) | 29% [10-48] (n=21) |
| OpenMM energy minimisation | 34 | 0.44 / 0.57 | 0.990 / 0.986 | 0.67 / 0.89 | 1.15 / 1.46 | 77% [62-92] (n=26) | 48% [29-71] (n=21) |
| OpenMM molecular dynamics | 34 | 1.12 / 1.35 | 0.951 / 0.943 | 1.42 / 1.50 | 1.62 / 1.86 | 58% [38-73] (n=26) | 29% [10-48] (n=21) |
| AlphaFold 3 (AlphaFold Server) | 34 | 0.47 / 0.68 | 0.993 / 0.986 | 0.82 / 1.06 | 0.87 / 1.22 | 85% [69-96] (n=26) | 76% [57-90] (n=21) |
| Second experimental structure (reference) | 34 | 0.27 / 0.48 | 0.995 / 0.986 | 0.57 / 0.89 | 0.34 / 0.85 | 88% [77-100] (n=26) | 71% [52-90] (n=21) |

Values are median / mean; chi columns give success rate [95% bootstrap CI].


For the 34 pairs with a second experimental structure of the mutant, two
independent experiments agree on chi1 for 88% of mutated residues, with a median
side-chain RMSD of 0.34 Å. AlphaFold 3 and EvoEF2 both get chi1 right for 85% of these residues, close to
this experimental level, but their median side-chain RMSDs (0.87 and 0.81 Å) are
still more than twice as large. There is room for improvement in placing the side chain precisely, even
when the rotamer is right. The global CA RMSD between two experiments (median
0.27 Å) is almost as large as the wild-type-to-mutant difference. This confirms
that most of the global difference in the dataset is experimental variation, not
an effect of the mutation.

## 4.4 Buried and exposed sites

![Figure 6. Mean side-chain RMSD of the mutated residue at buried sites (relative solvent accessibility below 20%) and exposed sites.](figures/fig5_buried_vs_exposed.png)

All methods were more accurate at buried sites than at exposed ones (Figure 6).
This is expected: a buried side chain is tightly packed by its neighbours, so
there are few possible positions, while an exposed side chain is mobile and may
be shaped by crystal contacts that no method models.

## 4.5 Molecular dynamics: accuracy and what it adds

All 100 MD simulations finished (a median of 39 CPU minutes per pair, range
4-99 minutes, on GitHub Actions runners). This section first reports MD as a
predictor, like the other methods, and then asks what else the simulations tell
us. The extra analyses (`scripts/14_md_analysis.py`) use only files that the
pipeline already writes.

### 4.5.1 MD as a predictor of the crystal structure

MD was the least accurate method by coordinate accuracy. The median global CA
RMSD to the experimental mutant was 1.23 Å, about
three and a half times that of the unchanged wild type (0.35 Å;
Table 5), and the median TM-score was 0.95. During the
100 ps free simulation the backbone moved a median of 1.37 Å (CA RMSD) away
from its starting position. On the mutated side chain MD did about as well as
the naive substitution it started from (chi1 correct for
68% against 71%).

This is the expected behaviour of a short simulation, not a failure of the
software. The simulation removes the protein from its crystal, where neighbouring
molecules hold it in place, and lets it move at room temperature in a simplified
water model. The protein relaxes toward the shape the force field prefers and
fluctuates around it, so any single snapshot is further from the crystal than the
starting model. The useful question is therefore not "is the MD snapshot the
crystal structure?" but "what does the motion tell us?".

### 4.5.2 MD can leave a wrong starting rotamer; minimisation cannot

Table 8. How each method changed the chi1 angle of the naive (PDBFixer) model, for the 72 mutated residues that have a chi1 angle. Fixed: naive chi1 wrong, method right. Broken: naive chi1 right, method wrong. McNemar p: exact test on fixed versus broken (not corrected for multiple comparisons).

| Method | Residues | Naive chi1 wrong | Fixed | Broken | Kept right | Still wrong | McNemar p |
|---|---|---|---|---|---|---|---|
| OpenMM energy minimisation | 72 | 21 | 2 | 1 | 50 | 19 | 1 |
| OpenMM molecular dynamics | 72 | 21 | 5 | 7 | 44 | 16 | 0.77 |
| FASPR | 72 | 21 | 11 | 9 | 42 | 10 | 0.82 |
| EvoEF2 | 72 | 21 | 11 | 3 | 48 | 10 | 0.057 |
| AlphaFold 3 | 72 | 21 | 14 | 2 | 49 | 7 | 0.0042 |
| MODELLER | 72 | 21 | 10 | 10 | 41 | 11 | 1 |


Both OpenMM methods start from the naive PDBFixer model. Of the 72 mutated
residues that have a chi1 angle, the naive model had chi1 wrong for
21 (Table 8). Energy minimisation changed chi1 for only
3 residues (2 fixed,
1 broken): it moves atoms only downhill to the nearest
energy minimum, so a side chain in the wrong rotamer stays there. MD changed chi1
for 12 residues (5 fixed,
7 broken). At 300 K the side chain can cross the energy
barriers between rotamers, which is a real capability that minimisation lacks.
In 100 ps, however, these jumps were not yet directed towards the experimental
rotamer. Methods that choose the rotamer directly with an energy or a learned
score did much better: AlphaFold 3 fixed 14 and broke
2 (McNemar p = 0.004, uncorrected), and
EvoEF2 fixed 11 and broke 3. Longer
simulations, or several short ones started from different rotamers, would be
needed for MD to settle into the right state.

### 4.5.3 MD maps where the structure is flexible and likely to differ

Table 9. Does the residue-by-residue displacement during MD match crystallographic mobility and the real wild-type-to-mutant differences? One Spearman correlation per protein (100 proteins); Wilcoxon test of the 100 values against zero.

| Comparison | Median rho | Proteins with rho > 0 | Wilcoxon p |
|---|---|---|---|
| MD displacement vs wild-type B-factor (Spearman, per protein) | 0.40 | 98/100 | 8e-18 |
| MD displacement vs wild-type-to-mutant CA shift (Spearman, per protein) | 0.29 | 95/100 | 3e-17 |
| Wild-type B-factor vs wild-type-to-mutant CA shift (Spearman, per protein) | 0.45 | 97/100 | 7e-18 |


![Figure 7. What MD adds. (A) Per-protein Spearman correlation between the residue displacement in MD, the wild-type crystallographic B-factors and the real wild-type-to-mutant CA shift (one point per protein). (B) ROC curves for finding residues whose CA moves by more than 1 Å between the wild-type and mutant crystals, ranking residues by MD displacement, by the wild-type B-factor, or by both.](figures/fig6_md_flexibility.png)

For every residue I measured how far its CA atom moved during the simulation
(final MD model against the starting wild-type coordinates, after superposing the
whole chain), and compared this, protein by protein, with two independent
experimental quantities:

* **Crystallographic B-factors of the wild type**, which measure how much each
  atom moves in the crystal. The MD displacement correlated positively with them
  in 98 of 100 proteins (median Spearman
  rho = 0.40; Wilcoxon p = 7.8e-18),
  although the simulation never saw the B-factors. The flexible loops and termini
  in the simulation are the flexible loops and termini in the crystal.
* **The real CA shift between the wild-type and mutant crystals.** The MD
  displacement correlated positively with it in
  95 of 100 proteins (median
  rho = 0.29; p = 2.9e-17).

To make this practical, I asked whether MD can pick out the residues that really
move. Of 18,904 residues in the 100 proteins, 935
(in 75 proteins) moved by more than 1 Å between the
wild-type and mutant crystals. Ranking the residues of each protein by MD
displacement found them with ROC AUC 0.70 (95% CI
0.65-0.76, bootstrapping proteins;
Figure 7B). This is at least as good as ranking by the wild-type B-factor, the
natural experimental baseline (AUC 0.68,
0.58-0.80), and combining the two gave AUC
0.72 (0.64-0.81).
The confidence intervals overlap, so the gain from combining is modest. The main
practical value is that MD obtains this information from the structure alone, so
it also works where no B-factors exist, for example on AlphaFold or NMR models,
and it can say which parts of any mutant model should be trusted least.

Finally, the motion was **not** concentrated near the mutation. The median
displacement of residues within 8 Å of the mutated residue
(0.78 Å) was the same as for the rest of the protein
(0.80 Å; larger near the site in
47 of 100 proteins, Wilcoxon
p = 0.98). A 100 ps simulation therefore reports the
protein's intrinsic flexibility rather than a specific response to the mutation.
This is consistent with Section 2: most of the differences between wild-type and
mutant crystals are in flexible regions, not caused by the mutation, and these
are exactly the regions MD identifies.

### 4.5.4 Summary of the MD results

MD should not be used to produce a single mutant structure for comparison with a
crystal: it was the least accurate method for that. It is useful for two other
things that the benchmark could measure: (i) a residue-level flexibility map
that agrees with crystallographic mobility and predicts where wild-type and
mutant structures differ, and (ii) the ability to escape a wrong starting
rotamer. Detecting mutation-specific effects would need longer simulations,
explicit water, and a direct comparison of wild-type and mutant ensembles; the
dataset and the workflow in the repository make such a study straightforward.

# 5. Discussion: which method for which purpose

| Goal | Recommended approach in this benchmark | Evidence |
|---|---|---|
| Backbone and residues far from the mutation | keep the experimental wild-type coordinates | no method beat the unchanged wild type on global or local RMSD on most pairs (Table 6) |
| Conformation of the mutated side chain | AlphaFold 3 with the wild type as template, or EvoEF2 | highest chi1 and chi1+chi2 accuracy (Table 5, Figure 5) |
| A fast, training-free, fixed-backbone model | EvoEF2 | best specialised tool; same accuracy as AlphaFold 3 on post-2021 mutants |
| Where the structure is flexible and a model is least reliable | short MD simulation | MD displacement tracks B-factors and real wild-type-to-mutant shifts (Table 9, Figure 7) |
| Escaping a wrong starting rotamer with physics alone | MD rather than minimisation | MD changed 4 times as many chi1 angles (Table 8) |
| Judging any of these methods | local and side-chain metrics, against the unchanged wild type | global scores are near-perfect for every method (Table 5) |

A practical pipeline that follows from these results is: keep the wild-type
backbone, take the side chains near the mutation from AlphaFold 3 or EvoEF2, and
use a short MD simulation to flag the regions where the model, and possibly the
real mutant, is likely to differ from the wild type.

# 6. Limitations

* **Crystal environment.** All methods model a single chain in isolation, while
  the experimental structures were solved in crystals with neighbouring molecules,
  ligands and water. Some differences between prediction and experiment come from
  this environment and cannot be predicted by any method here.
* **Benchmark size.** 100 pairs is enough to see large differences but not small
  ones; several pairwise differences were not statistically significant.
* **Single-chain entries only.** The benchmark uses entries with one protein chain
  in the deposited file. Mutations at protein-protein interfaces are not tested.
* **Short simulations.** 100 ps of molecular dynamics in implicit solvent is short.
  Longer simulations in explicit water might behave differently, but would cost
  hundreds of times more CPU time. Only the final MD frame was stored, so the
  flexibility analysis uses one displacement per residue rather than
  fluctuations averaged over a full trajectory.
* **Licensed tools.** FoldX and Rosetta need separate licence registration and were
  not included; EvoEF2 represents this family of energy-based tools.
* **AlphaFold 3 training data.** AlphaFold 3 was trained on PDB structures
  released up to 30 September 2021. 87 of the 100 mutant structures are older,
  so AlphaFold 3 may have seen them. On the 13 newer mutants
  (`results/tables/after_af3_training_cutoff.md`) its side-chain accuracy was
  similar to EvoEF2's, but 13 pairs are too few for a firm conclusion.

# 7. Conclusion

For a single point mutation, the most useful thing a method can do is put the
new side chain in the right place while leaving the rest of the structure alone.
AlphaFold 3, given the wild-type structure as a template, placed the new side
chain most accurately. But it also changed parts of the protein that the
mutation did not affect, and its advantage disappeared on the small set of
mutants it could not have seen during training. Among the tools that keep the
backbone fixed, the energy-based EvoEF2 was best. Methods that rebuild or
simulate the whole protein (MODELLER and short molecular dynamics) added errors
to the parts of the structure that the mutation did not change. A practical
combination would be to keep the wild-type backbone and take only the side
chains around the mutation from a method like AlphaFold 3 or EvoEF2. Molecular
dynamics was the least accurate way to predict the crystal structure, but the
only method that showed where the structure is flexible and likely to differ,
which makes it a useful complement rather than a competitor. Global measures
like RMSD and TM-score are not suitable for judging this task on their own,
because the unchanged wild-type structure already scores almost perfectly.

# 8. Code and data availability

* **Code:** <https://github.com/letscodehere/mutant-structure-benchmark>.
  Every number in this report is produced by the numbered scripts in `scripts/`
  (`run_all.sh` runs them in order), and all filtering thresholds are in
  `mutbench/config.py`.
* **Data:** the dataset tables, cleaned structures, every predicted structure
  (including the 100 MD models), and all scores are packaged by `scripts/12_make_zenodo_package.py` for Zenodo:
  *DOI to be added after upload (see `docs/ZENODO.md`).*
* **Software:** OpenMM 8.6.1, PDBFixer 1.12, MODELLER 10.9, FASPR, EvoEF2,
  AlphaFold 3 (AlphaFold Server), gemmi 0.7.5, TM-align (tmtools 0.3.0), SciPy,
  pandas.

# 9. Use of AI tools

I used an AI coding assistant (Claude) to help write and debug the scripts and to
draft parts of the text. I checked the design decisions, ran and inspected the
pipeline outputs, and made sure every number in the report comes from the result
files in the repository.

# References

1. Berman HM et al. The Protein Data Bank. *Nucleic Acids Res* 2000;28:235-242.
2. Abramson J et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature* 2024;630:493-500.
3. Sali A, Blundell TL. Comparative protein modelling by satisfaction of spatial restraints. *J Mol Biol* 1993;234:779-815.
4. Eastman P et al. OpenMM 8: molecular dynamics simulation with machine learning potentials. *J Phys Chem B* 2024;128:109-116.
5. Huang X, Pearce R, Zhang Y. FASPR: an open-source tool for fast and accurate protein side-chain packing. *Bioinformatics* 2020;36:3758-3765.
6. Huang X, Pearce R, Zhang Y. EvoEF2: accurate and fast energy function for computational protein design. *Bioinformatics* 2020;36:1135-1142.
7. Zhang Y, Skolnick J. TM-align: a protein structure alignment algorithm based on the TM-score. *Nucleic Acids Res* 2005;33:2302-2309.
8. Lindorff-Larsen K et al. Improved side-chain torsion potentials for the Amber ff99SB protein force field. *Proteins* 2010;78:1950-1958.
9. Onufriev A, Bashford D, Case DA. Exploring protein native states and large-scale conformational changes with a modified generalized Born model. *Proteins* 2004;55:383-394.
10. Shen MY, Sali A. Statistical potential for assessment and prediction of protein structures. *Protein Sci* 2006;15:2507-2524.
