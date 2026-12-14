"""Mutant-structure prediction methods.

Every method has the same interface:

    run(pair_dir: Path, info: dict, out_pdb: Path) -> dict

  pair_dir : data/processed/pairs/<pair_id>/ (contains wt.pdb, mut.fasta, ...)
  info     : one row of benchmark_pairs.csv (position, wt_aa, mut_aa, ...)
  out_pdb  : where to write the predicted mutant structure
  returns  : a dict of extra information (e.g. runtime notes)

The input is always the wild-type structure plus the mutation; nothing from
the experimental mutant structure is ever given to a method.
"""
