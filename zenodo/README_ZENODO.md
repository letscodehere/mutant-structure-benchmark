# Mutant structure benchmark - data and results (v1)

Companion data for https://github.com/letscodehere/mutant-structure-benchmark

## Contents

dataset/
  dataset_all_pairs.csv      6,725 wild-type / single-point-mutant X-ray structure pairs
                             (PDB snapshot 2026-01-01), one row per pair
  benchmark_pairs.csv        the 100-pair non-redundant benchmark subset
  mutant_replicates.csv      benchmark pairs with a second experimental mutant structure
  pairs/<pair_id>/           cleaned structures for each benchmark pair:
      wt.pdb                 wild-type chain (method input)
      mut_exp.pdb            experimental mutant chain (reference)
      mut_replicate.pdb      second experimental mutant structure (if available)
      wt_template.cif        wild-type chain used as AlphaFold 3 template
      wt.fasta, mut.fasta    sequences
  filtering/                 candidate pairs, QC decision for every candidate, filter counts
results/
  predictions/<method>/<pair_id>.pdb   predicted mutant structures
  metrics_per_pair.csv       all accuracy scores, one row per pair and method
  tables/                    summary tables and statistical tests
  dataset_stats/             dataset statistics
  alphafold3_server_jobs/    AlphaFold Server input files

## Pair identifiers

<wt_pdb>_<chain>__<mutant_pdb>_<chain>__<mutation>, e.g. 1ris_A__1lou_A__L30A.
Residues in all structure files are numbered by their position in the SEQRES
sequence (1..N), identical across wild type, mutant and predictions.

## Main columns of dataset_all_pairs.csv

wt_pdb, wt_chain, mut_pdb, mut_chain, position, wt_aa, mut_aa, mutation, length,
wt_resolution, mut_resolution, wt_rfree, mut_rfree, uniprot, title,
exp_ca_rmsd (CA RMSD wild type vs mutant, A), exp_site_ca_shift (A),
ligand_near_site, site_bfactor_z, wt_release, mut_release, wt_sequence.

Licence: CC BY 4.0. Structures are derived from the Protein Data Bank (CC0).
