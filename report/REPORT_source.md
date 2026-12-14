---
title: "Predicting the structure of single-point protein mutants: a PDB dataset and a benchmark of seven methods"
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
   RMSD between wild type and mutant is 0.36 Å, about the same as the
   difference between two independent crystal structures of the *same* mutant.
2. **Global scores cannot tell the methods apart.** Every method that keeps the
   wild-type backbone gets exactly the same global RMSD and TM-score as simply
   returning the wild-type structure. The useful comparison is local: the
   mutated side chain and its neighbours.
3. **On the mutated side chain, EvoEF2 was the most accurate** (correct chi1 angle for
   {{M:evoef2:chi1_ok_pct}} of residues, versus {{M:pdbfixer:chi1_ok_pct}} for
   the naive baseline). The differences between the side-chain methods are
   modest and only some are statistically significant.
4. **Methods that move the whole structure made it worse.** MODELLER, which
   rebuilds the full model, and molecular dynamics, which lets the structure
   move, both ended further from the experimental mutant than the unchanged
   wild type.

{{AF3_STATUS}}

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

{{TABLE:funnel}}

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

{{TABLE:dataset}}

![Figure 1. Overview of the full dataset: (a) chain length, (b) resolution, (c) CA RMSD between wild type and mutant, (d) release year of the mutant structure.](figures/fig1_dataset_overview.png)

**Size and redundancy.** The 6,725 pairs come from 2,194 proteins, but the
distribution is uneven: the five most common proteins (staphylococcal nuclease,
T4 lysozyme, hen egg-white lysozyme, the SARS-CoV-2 polyprotein (P0DTD1, the
entry for the main protease) and a diphthine synthase) contribute 736 pairs. This
is why the benchmark uses one pair per protein.

**Composition.** Mutations to alanine are by far the most common (29% of
pairs), reflecting the popularity of alanine scanning. About half of the
substitutions (51%) replace a residue with a smaller one and a quarter (25%) with
a larger one (Figure 2). In 41% of pairs a ligand sits within 5 Å of the mutated
residue, often because the mutation was made to study an active site.

![Figure 2. Wild-type to mutant substitutions in the full dataset (colour = log10 of the count).](figures/fig2_substitution_matrix.png)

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

{{TABLE:methods}}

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

{{TABLE:metrics}}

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

{{TABLE:main}}

![Figure 3. Distribution of the three RMSD metrics on the 100 benchmark pairs (box = interquartile range, line = median, dots = individual pairs).](figures/fig3_rmsd_by_method.png)

**Global structure.** PDBFixer, FASPR and EvoEF2 never move the backbone, so
their global CA RMSD and TM-score are *identical* to those of the unchanged wild
type on all 100 pairs. These scores are therefore not informative for comparing
methods: the median TM-score is above 0.99 even when nothing is predicted.
{{TEXT:global_movers}}

**Local structure around the mutation.** The local RMSD (all atoms of residues
within 8 Å of the mutation) shows the same pattern. No method placed the
neighbourhood closer to the experimental mutant than the unchanged wild type.
Methods that change more atoms tend to score worse: EvoEF2 repacks the
neighbouring side chains and is worse than the wild type on 56 of 100 pairs and
better on 12 (Table 6). {{TEXT:local_movers}}

{{TABLE:vs_wt}}

## 4.2 The mutated side chain

This is the part of the structure that really changes, and here the methods
differ (Figure 4).

![Figure 4. Fraction of mutated residues whose chi1 (blue) and both chi1 and chi2 (orange) side-chain angles are within 40 degrees of the experimental structure. Error bars: 95% bootstrap confidence intervals.](figures/fig4_chi_accuracy.png)

* **EvoEF2** gave the most accurate mutated side chains (median side-chain RMSD
  {{M:evoef2:site_sc_rmsd_median}} Å, chi1 correct for {{M:evoef2:chi1_ok_pct}}).
  It was significantly better than the naive PDBFixer substitution
  (Wilcoxon, Holm-corrected p = {{P:site_sc_rmsd:pdbfixer:evoef2}}) and than
  MODELLER (p = {{P:site_sc_rmsd:evoef2:modeller}}).
* **FASPR** was in between (median {{M:faspr:site_sc_rmsd_median}} Å). Its
  differences from EvoEF2 and from PDBFixer were not statistically significant
  on 100 pairs.
* **MODELLER** produced the least accurate side chains among the predictors
  (median {{M:modeller:site_sc_rmsd_median}} Å; chi1 and chi2 both correct in only
  {{M:modeller:chi12_ok_pct}} of cases).
{{TEXT:md_sidechain}}

The naive substitution already gets chi1 right in {{M:pdbfixer:chi1_ok_pct}} of
cases. This is because many mutations go to small residues (Ala, Gly, Ser) or keep
a similar shape (for example Asp to Asn), where the template orientation is
already close to correct.

## 4.3 How good is "good"? Comparison with a second experiment

{{TABLE:replicate}}

For the 34 pairs with a second experimental structure of the mutant, two
independent experiments agree on chi1 for 88% of mutated residues, with a median
side-chain RMSD of 0.34 Å. EvoEF2's chi1 accuracy on these pairs (85%) is close to
this experimental level, but its side-chain RMSD is still more than twice as
large. There is room for improvement in placing the side chain precisely, even
when the rotamer is right. The global CA RMSD between two experiments (median
0.27 Å) is almost as large as the wild-type-to-mutant difference. This confirms
that most of the global difference in the dataset is experimental variation, not
an effect of the mutation.

## 4.4 Buried and exposed sites

![Figure 5. Mean side-chain RMSD of the mutated residue at buried sites (relative solvent accessibility below 20%) and exposed sites.](figures/fig5_buried_vs_exposed.png)

All methods were more accurate at buried sites than at exposed ones (Figure 5).
This is expected: a buried side chain is tightly packed by its neighbours, so
there are few possible positions, while an exposed side chain is mobile and may
be shaped by crystal contacts that no method models.

## 4.5 Molecular dynamics

{{TEXT:md_section}}

# 5. Limitations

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
  hundreds of times more CPU time.
* **Licensed tools.** FoldX and Rosetta need separate licence registration and were
  not included; EvoEF2 represents this family of energy-based tools.
{{TEXT:af3_limitation}}

# 6. Conclusion

For a single point mutation, the most useful thing a method can do is put the
new side chain in the right place while leaving the rest of the structure alone.
The fixed-backbone, energy-based tool EvoEF2 did this best. Methods that rebuild
or simulate the whole protein (MODELLER and short molecular dynamics) added errors
to the parts of the structure that the mutation did not change. Global measures
like RMSD and TM-score are not suitable for judging this task on their own,
because the unchanged wild-type structure already scores almost perfectly.

# 7. Code and data availability

* **Code:** <https://github.com/letscodehere/mutant-structure-benchmark>.
  Every number in this report is produced by the numbered scripts in `scripts/`
  (`run_all.sh` runs them in order), and all filtering thresholds are in
  `mutbench/config.py`.
* **Data:** the dataset tables, cleaned structures, every predicted structure, and
  all scores are packaged by `scripts/12_make_zenodo_package.py` for Zenodo:
  {{ZENODO}}
* **Software:** OpenMM 8.6.1, PDBFixer 1.12, MODELLER 10.9, FASPR, EvoEF2,
  AlphaFold 3 (AlphaFold Server), gemmi 0.7.5, TM-align (tmtools 0.3.0), SciPy,
  pandas.

# 8. Use of AI tools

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
