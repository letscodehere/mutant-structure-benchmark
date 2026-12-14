"""Step 5: build the final dataset table and pick the benchmark subset.

Full dataset  = every pair that passed QC (data/processed/dataset_all_pairs.csv).

Benchmark set = a smaller, non-redundant subset used to run the prediction
methods (some of them, like MD and AlphaFold 3, are expensive):
  * both entries contain a single protein chain in the deposited file, so the
    chain can be modelled on its own without missing partner chains;
  * sequence length <= 300 residues (keeps MD affordable on a CPU);
  * at most one pair per protein (UniProt accession), so one well-studied
    protein such as T4 lysozyme cannot dominate the averages;
  * then a random sample (fixed seed) of TARGET_PAIRS pairs.
Selection never looks at how different the two structures are, so it does
not bias the benchmark toward easy or hard cases.
"""
import hashlib
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import INTERIM, PROCESSED, RANDOM_SEED  # noqa: E402

BENCH_MAX_LEN = 300
BENCH_SIZE = 100


def main():
    qc = pd.read_csv(INTERIM / "qc_pairs.csv")
    full = qc[qc.status == "pass"].drop(columns=["status", "pair_index"]).copy()
    full["uniprot"] = full["uniprot"].fillna("")
    for col in ["position", "length", "wt_protein_chains", "mut_protein_chains", "wt_other_engineered"]:
        full[col] = full[col].astype(int)
    # group key for redundancy: UniProt accession, or the WT sequence if no UniProt link
    full["protein_group"] = [u if u else "seq:" + hashlib.md5(s.encode()).hexdigest()[:10] for u, s in zip(full.uniprot, full.wt_sequence)]
    full["pair_id"] = [f"{w}_{wc}__{m}_{mc}__{mu}" for w, wc, m, mc, mu in
                       zip(full.wt_pdb, full.wt_chain, full.mut_pdb, full.mut_chain, full.mutation)]
    full = full.sort_values("pair_id").reset_index(drop=True)
    PROCESSED.mkdir(parents=True, exist_ok=True)
    full.to_csv(PROCESSED / "dataset_all_pairs.csv", index=False)

    steps = {"pairs passing QC (full dataset)": len(full)}
    pool = full[(full.wt_protein_chains == 1) & (full.mut_protein_chains == 1)]
    steps["single protein chain in both entries"] = len(pool)
    pool = pool[pool.length <= BENCH_MAX_LEN]
    steps[f"length <= {BENCH_MAX_LEN}"] = len(pool)
    one_per_protein = pool.groupby("protein_group", group_keys=False).sample(n=1, random_state=RANDOM_SEED)
    steps["one pair per protein (UniProt)"] = len(one_per_protein)
    bench = one_per_protein.sample(n=min(BENCH_SIZE, len(one_per_protein)), random_state=RANDOM_SEED)
    bench = bench.sort_values("pair_id").reset_index(drop=True)
    steps["random benchmark sample"] = len(bench)
    bench.to_csv(PROCESSED / "benchmark_pairs.csv", index=False)
    pd.Series(steps).to_csv(INTERIM / "benchmark_selection_counts.csv", header=["pairs"])
    for k, v in steps.items():
        print(f"{k:45s} {v:>6}")


if __name__ == "__main__":
    main()
