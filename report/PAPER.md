---
title: "Predicting the structure of single-point protein mutants: a PDB-wide dataset and a benchmark of side-chain, comparative-modelling, molecular-dynamics and deep-learning methods"
author: "Siddharth Goswami"
date: "December 2026"
---

# Abstract

**Motivation.** Protein engineering and variant interpretation often need the
three-dimensional structure of a mutant when only the wild-type structure is
known. Many tools can build such a model, but they are rarely tested against
experimental mutant structures, and it is unclear what each kind of method
contributes.

**Results.** I built a reproducible dataset of 6,725 X-ray structure pairs from
the Protein Data Bank (PDB) in which a wild-type protein and its mutant differ at
exactly one residue (2,194 proteins). On a non-redundant subset of 100 pairs I
benchmarked seven approaches: naive substitution (PDBFixer), side-chain packing
(FASPR), an energy-based mutant builder (EvoEF2), comparative modelling
(MODELLER), energy minimisation and molecular dynamics (MD; OpenMM), and
AlphaFold 3. A single mutation changes the structure very little (median CA RMSD
0.36 Å), so global scores such as TM-score could not separate the methods. On
the mutated side chain, AlphaFold 3 was most accurate (chi1 correct for
88%), followed by EvoEF2 (82%); the
difference between the two was not significant after correction, and it vanished
on mutants released after AlphaFold 3's training cut-off. Fixed-backbone tools
never lost accuracy away from the mutation, while methods that rebuild or
simulate the whole protein did. MD was the weakest predictor of crystal
coordinates, but it provided information that no other method gives: from a
single 100 ps simulation, the residue-by-residue motion correlated with
crystallographic B-factors in 98 of 100
proteins and identified residues that really differ between the wild-type and
mutant crystals (ROC AUC 0.70), as well as B-factors do.

**Availability.** Code: <https://github.com/letscodehere/mutant-structure-benchmark>.
Data: *DOI to be added after upload (see `docs/ZENODO.md`).*

# 1. Introduction

Most studies of protein mutations ask how a substitution changes stability or
function. Underneath both lies a structural question: where do the atoms go after
the mutation? An accurate mutant model can explain the effect of a mutation and is
the input for stability predictors, docking and design.

Mutant models can be built in several ways. The simplest replace the side chain
and leave everything else untouched. Side-chain packers and energy-based tools
(FASPR, EvoEF2, FoldX, Rosetta) choose the new side chain's conformation and may
adjust its neighbours. Comparative modelling (MODELLER) and deep learning
(AlphaFold 3) rebuild the whole protein from its sequence and a template.
Molecular dynamics (MD) lets the structure move at a physical temperature
around the new residue.

These methods answer slightly different questions, and they are rarely compared
on the same experimental data. A fair comparison needs cases in which both the
wild-type and mutant structures have been solved, so every prediction can be
checked against a real answer. The PDB contains thousands of such pairs, but they
are not labelled as pairs.

This work makes four contributions:

1. **A dataset** of 6,725 wild-type / single-mutant X-ray pairs from the whole
   PDB, built with documented, reproducible filters.
2. **A benchmark** of seven methods on 100 non-redundant pairs, with every method
   given the same input: the wild-type structure and the mutation.
3. **Two reference points** that make the numbers interpretable: the unchanged
   wild type (what a method must beat) and a second, independent crystal
   structure of the same mutant (the best that can be expected).
4. **An analysis of what MD adds** beyond coordinate accuracy: rotamer changes
   and a residue-level map of where the structure is likely to differ.

# 2. Methods

![Figure 1. Workflow. Part 1 builds the dataset from a frozen PDB snapshot; Part 2 benchmarks seven methods on a non-redundant subset.](figures/fig0_workflow.png)

## 2.1 Dataset construction

All data come from one frozen copy of the PDB (RCSB snapshot of 1 January 2026,
AWS Open Data). I kept protein chains from X-ray structures at 2.5 Å resolution
or better, 50-400 residues long and made of the 20 standard amino acids, and
merged identical sequences (71,170 unique sequences). I then found all pairs of
equal-length sequences that differ at exactly one position. If two sequences
differ at one position, either their first halves or their second halves are
identical, so grouping sequences by each half finds every pair without an
all-against-all search (14,833 pairs).

The wild type was assigned from the depositors' annotation of differences from
the UniProt reference (`_struct_ref_seq_dif` in mmCIF): a pair was kept only if
one entry labels the position an *engineered mutation* whose reference residue
matches the other entry, and the other entry has no annotation there. Both
structures then had to have R-free ≤ 0.30, at least 90% of residues modelled, the
mutated residue and five neighbours on each side modelled, and a complete side
chain at the site. This left **6,725 pairs** (Figure 1; full filter counts in the
accompanying report).

## 2.2 Benchmark subset

For the benchmark I required a single protein chain in both entries, length ≤ 300
residues and at most one pair per protein (UniProt), and drew 100 pairs at random
(seed 2027). The one-per-protein rule matters: staphylococcal nuclease and T4
lysozyme alone contribute 442 pairs to the full dataset. Each chain was cleaned
(waters, ligands, hydrogens and alternate conformations removed) and renumbered
by sequence position, so that residue *i* is the same residue in every structure.
34 pairs have a second, independent crystal structure of the mutant.

## 2.3 Methods benchmarked

Every method receives the cleaned wild-type structure and the mutation; none
sees the experimental mutant.

* **PDBFixer 1.12** (naive baseline): new side chain from an ideal template, no
  optimisation.
* **FASPR**: best rotamer from the Dunbrack 2010 library for the mutated residue;
  all other atoms fixed.
* **EvoEF2 BuildMutant**: mutates the residue and re-optimises it and its
  neighbouring side chains with a physics- and knowledge-based energy (fixed
  backbone; similar in spirit to FoldX BuildModel).
* **MODELLER 10.9**: comparative modelling with the wild type as template; five
  models, lowest DOPE score kept.
* **OpenMM energy minimisation**: PDBFixer model, up to 1,000 steps, AMBER
  ff99SB-ILDN with OBC implicit solvent.
* **OpenMM molecular dynamics**: the same start, 20 ps equilibration with weak
  backbone restraints, then 100 ps free simulation at 300 K (4 fs steps with
  hydrogen-mass repartitioning). The prediction is the frame closest to the
  average structure, briefly minimised. All 100 simulations ran on CPU (GitHub
  Actions), a median of 39 minutes each (range 4-99).
* **AlphaFold 3** (AlphaFold Server): mutant sequence plus the wild-type
  structure as a custom template, with the server's template search limited to
  structures released before the mutant was first deposited.

## 2.4 Metrics and statistics

Predictions are compared with the experimental mutant over residues present in
both: **global CA RMSD** and **TM-score** (whole chain); **local RMSD** (all heavy
atoms within 8 Å of the mutated side chain after superposing only this region;
the mutated residue contributes backbone and CB only, so all methods are scored
on the same atoms); **mutated side-chain RMSD** (symmetric atoms may swap); and
**chi1** and **chi1+chi2 accuracy** (dihedral within 40° of the experiment).
I report medians and means with 95% bootstrap confidence intervals, and compare
methods with the Friedman test and pairwise Wilcoxon signed-rank tests with Holm
correction.

## 2.5 Additional analysis of the MD runs

Accuracy against one crystal structure is not the only thing MD can offer, so I
asked two further questions of the existing simulations.

**Rotamer changes.** For each of the 72 mutated residues that have a chi1 angle,
I recorded whether a method kept, fixed or broke the chi1 of the naive PDBFixer
model, which is the starting point for both OpenMM methods.

**Flexibility.** For every residue I computed the MD displacement: the CA
distance between the final MD model and the starting wild-type coordinates after
global superposition. I compared it, protein by protein (Spearman correlation),
with (i) the crystallographic B-factors of the wild-type entry, a measure of
atomic mobility in the crystal, and (ii) the real CA shift between the
wild-type and mutant crystals. I also asked whether the MD displacement can pick
out the residues whose CA moves by more than 1 Å between the two crystals (ROC
AUC on within-protein ranks, 95% CI by bootstrapping proteins), using the
wild-type B-factor as a baseline that is also available before any mutant is
solved.

# 3. Results

## 3.1 A single mutation rarely changes the overall structure

![Figure 2. The full dataset (6,725 pairs): (a) chain length, (b) resolution, (c) CA RMSD between wild type and mutant, (d) release year of the mutant structure.](figures/fig1_dataset_overview.png)

The 6,725 pairs cover 2,194 proteins (median length 215 residues; median
resolution 1.6 Å wild type, 1.8 Å mutant; Figure 2). Mutations to alanine make up
29%, half of all substitutions (51%) replace a residue with a smaller one, and
41% of sites have a ligand within 5 Å.

The median global CA RMSD between wild type and mutant is **0.36 Å**, and 88% of
pairs differ by less than 1 Å. Two independent crystal structures of the same
mutant differ by a median of 0.27 Å, so most of the wild-type-to-mutant
difference is ordinary experimental variation. This sets the frame for the
benchmark: the unchanged wild type is already a very good answer for the
backbone, and the real task is local.

## 3.2 Global scores cannot separate methods; local scores can

Table 1. Accuracy of each method on the benchmark pairs.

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


PDBFixer, FASPR and EvoEF2 never move the backbone, so their global RMSD and
TM-score equal those of the unchanged wild type on all 100 pairs (Table 1). The
methods that rebuild or relax the whole protein moved the backbone away from the
experiment: AlphaFold 3 had a higher global CA RMSD than the wild type on
64 of 100 pairs, MODELLER on
83, energy minimisation on
96 and MD on 99. Even so,
all median TM-scores were ≥ 0.95, so global scores alone would make every method
look excellent.

Around the mutation the picture is similar. No method brought the 8 Å
neighbourhood closer to the experiment than the unchanged wild type on most
pairs. EvoEF2, which re-optimises nearby side chains, was worse than the wild
type on 56 pairs and better on
12.

![Figure 3. Distributions of global CA RMSD, local RMSD and mutated side-chain RMSD on the 100 benchmark pairs.](figures/fig3_rmsd_by_method.png)

## 3.3 The mutated side chain: AlphaFold 3 and EvoEF2 are best

The mutated side chain is where the methods really differ (Figures 3 and 4).
AlphaFold 3 was most accurate: median side-chain RMSD
0.61 Å, chi1 correct for
88% and chi1+chi2 for 76% of
residues. It was clearly better than the naive substitution (Holm-corrected
p = 9.7e-06), FASPR
(p = 0.018) and MODELLER
(p = 7.6e-06). EvoEF2 was the best specialised
tool (median 0.80 Å, chi1
82%); its difference from AlphaFold 3 was not significant
after correction (p = 0.059). MODELLER most often
got chi2 wrong (chi1+chi2 correct for 36%).

On the 34 pairs with a second crystal structure, the two experiments agree on
chi1 for 88% of mutated residues; AlphaFold 3 and EvoEF2 both reach 85% there,
close to this ceiling, although their side-chain RMSDs (0.87 and 0.81 Å) remain
well above the 0.34 Å between experiments. All methods were more accurate at
buried sites (59% of the benchmark) than at exposed ones, where side chains are
mobile and often shaped by crystal contacts.

![Figure 4. Fraction of mutated residues with chi1 (blue) and chi1+chi2 (orange) within 40° of the experiment, with 95% bootstrap confidence intervals.](figures/fig4_chi_accuracy.png)

## 3.4 Rotamer changes: MD can leave the starting rotamer, minimisation cannot

Table 2. How each method changed the chi1 angle of the naive (PDBFixer) model, for the 72 mutated residues that have a chi1 angle. Fixed: naive chi1 wrong, method right. Broken: naive chi1 right, method wrong. McNemar p: exact test on fixed versus broken (not corrected for multiple comparisons).

| Method | Residues | Naive chi1 wrong | Fixed | Broken | Kept right | Still wrong | McNemar p |
|---|---|---|---|---|---|---|---|
| OpenMM energy minimisation | 72 | 21 | 2 | 1 | 50 | 19 | 1 |
| OpenMM molecular dynamics | 72 | 21 | 5 | 7 | 44 | 16 | 0.77 |
| FASPR | 72 | 21 | 11 | 9 | 42 | 10 | 0.82 |
| EvoEF2 | 72 | 21 | 11 | 3 | 48 | 10 | 0.057 |
| AlphaFold 3 | 72 | 21 | 14 | 2 | 49 | 7 | 0.0042 |
| MODELLER | 72 | 21 | 10 | 10 | 41 | 11 | 1 |


Table 2 shows how each method changed the naive model's chi1. Of the 72 residues,
the naive model had chi1 wrong for 21. Energy
minimisation changed chi1 for only 3 residues
(2 fixed, 1 broken), because it only
slides down to the nearest energy minimum. MD changed 12
(5 fixed, 7 broken): at 300 K the side
chain can cross rotamer barriers, but in 100 ps these changes were not yet
directed towards the experimental rotamer. AlphaFold 3 fixed
14 and broke 2 (McNemar
p = 0.004, uncorrected), and EvoEF2 fixed 11 and
broke 3. Selecting rotamers by an
energy or a learned score is therefore far more efficient than waiting for a
short simulation to find them.

## 3.5 What MD adds: a map of where the structure is likely to differ

Table 3. Does the residue-by-residue displacement during MD match crystallographic mobility and the real wild-type-to-mutant differences? One Spearman correlation per protein (100 proteins); Wilcoxon test of the 100 values against zero.

| Comparison | Median rho | Proteins with rho > 0 | Wilcoxon p |
|---|---|---|---|
| MD displacement vs wild-type B-factor (Spearman, per protein) | 0.40 | 98/100 | 8e-18 |
| MD displacement vs wild-type-to-mutant CA shift (Spearman, per protein) | 0.29 | 95/100 | 3e-17 |
| Wild-type B-factor vs wild-type-to-mutant CA shift (Spearman, per protein) | 0.45 | 97/100 | 7e-18 |


Although MD was the least accurate predictor of crystal coordinates, its
residue-level motion carried real structural information (Table 3, Figure 5).
The MD displacement correlated positively with the wild-type B-factors in
98 of 100 proteins (median
rho = 0.40), even though the simulation never saw them.
More importantly for mutant prediction, it correlated with the real CA shift
between the wild-type and mutant crystals in
95 of 100 proteins (median
rho = 0.29).

Of 18,904 residues, 935 moved by more than 1 Å
between the two crystals. Ranking residues by MD displacement found them with
AUC 0.70 (95% CI 0.65-0.76),
at least as well as ranking by the experimental B-factor (AUC
0.68, 0.58-0.80).
Combining the two gave AUC 0.72; the confidence intervals
overlap, so the gain is modest. The practical value is that MD obtains this
information from the structure alone, so it can be used where no B-factors exist,
for example on predicted or NMR models.

The motion was not concentrated near the mutation: the median displacement within
8 Å of the site (0.78 Å) was the same as elsewhere
(0.80 Å; p = 0.98). A 100 ps
simulation therefore reports the protein's intrinsic flexibility, not a specific
response to the mutation. The regions that differ between two crystals are
mostly the flexible ones, which is why the MD map is useful.

![Figure 5. What MD adds. (A) Per-protein Spearman correlation between the residue displacement in MD, the wild-type B-factors and the real wild-type-to-mutant CA shift. (B) ROC curves for finding residues whose CA moves by more than 1 Å between the wild-type and mutant crystals.](figures/fig6_md_flexibility.png)

## 3.6 AlphaFold 3 and its training data

AlphaFold 3 was trained on PDB structures released up to 30 September 2021, and
87 of the 100 benchmark mutants are older. On the 13 newer mutants, AlphaFold 3
and EvoEF2 both got chi1 right for 7 of 10 residues. Thirteen pairs are too few
for a firm conclusion, but part of AlphaFold 3's lead may come from having seen
these proteins, or close relatives, during training.

# 4. Discussion

**Which method for which purpose.** The results suggest a division of labour.
For the mutated side chain, AlphaFold 3 (with the wild type as template) and
EvoEF2 are the best choices; EvoEF2 is fast, free of training-set overlap and
never moves the backbone. For everything away from the mutation, the experimental
wild-type coordinates are better than any rebuilt model. A practical pipeline is
therefore to keep the wild-type backbone and replace only the side chains near
the mutation with those from AlphaFold 3 or EvoEF2. MD belongs in a different
role: assessing where the structure is flexible and where a model's coordinates
should be trusted least.

**The role of MD.** A short MD simulation is not a structure-prediction method:
it removes the crystal environment and lets the protein relax toward its
force-field equilibrium, so any snapshot moves away from the crystal. This study
shows what MD does provide at a median cost of 39 CPU minutes per protein: a
residue-level flexibility map that agrees with crystallographic mobility and
predicts where wild-type and mutant structures differ, and the ability to leave
a wrong starting rotamer, which minimisation lacks. Detecting mutation-specific
effects would need longer simulations and a direct comparison of wild-type and
mutant ensembles, ideally in explicit solvent; the dataset makes such a study
straightforward.

**How to evaluate mutant models.** Global RMSD and TM-score were almost the same
for every method and for the unchanged wild type. Benchmarks should report local
and side-chain metrics, always next to the unchanged wild type and, where
possible, a second experimental structure.

**Limitations.** (i) All methods modelled a single chain, while the experiments
were crystals with neighbours, ligands and water. (ii) With 100 pairs, several
differences were not significant after correction. (iii) Interface mutations
were not tested. (iv) The MD protocol was short and used implicit solvent
because of the CPU budget, and only the final frame was kept, so per-residue
fluctuations were estimated from one displacement rather than a full ensemble.
(v) FoldX and Rosetta need separate licences; EvoEF2 represents this family.
(vi) AlphaFold 3 may have seen most benchmark mutants during training.

# 5. Conclusion

I built a reproducible dataset of 6,725 wild-type / single-mutant structure pairs
from the PDB and used a non-redundant 100-pair subset to benchmark seven methods.
A point mutation rarely changes the overall fold, so the main task is to place the
new side chain: AlphaFold 3 and EvoEF2 did this best, and fixed-backbone methods
preserved the rest of the structure. Molecular dynamics was the least accurate
predictor of crystal coordinates but the only method that showed where the
structure is likely to change. Future benchmarks should use local metrics,
compare against the unchanged wild type, and treat MD as a source of flexibility
information rather than of a single structure.

# Code and data availability

Code: <https://github.com/letscodehere/mutant-structure-benchmark>. Every number
in this paper is produced by the scripts in the repository; thresholds are in
`mutbench/config.py`. Data (dataset tables, cleaned structures, all predictions,
MD outputs and scores): *DOI to be added after upload (see `docs/ZENODO.md`).*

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
