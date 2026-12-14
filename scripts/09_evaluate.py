"""Step 9: score every prediction against the experimental mutant structure.

Reads  results/predictions/<method>/<pair_id>.pdb for every method present
       (+ the experimental replicate, when one exists, as a reference row)
Writes results/metrics_per_pair.csv  (one row per pair x method)
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import PROCESSED, RESULTS  # noqa: E402
from mutbench.metrics import evaluate  # noqa: E402

PAIRS = PROCESSED / "pairs"


def score(job):
    method, pair_id, pred, position = job
    row = dict(method=method, pair_id=pair_id)
    try:
        row.update(evaluate(pred, PAIRS / pair_id / "mut_exp.pdb", position))
        row["scored"] = True
    except Exception as e:  # noqa: BLE001
        row.update(scored=False, error=f"{type(e).__name__}: {e}")
    return row


def main():
    bench = pd.read_csv(PROCESSED / "benchmark_pairs.csv")
    jobs = []
    methods = sorted(p.name for p in (RESULTS / "predictions").iterdir() if p.is_dir())
    for row in bench.itertuples():
        for m in methods:
            pred = RESULTS / "predictions" / m / f"{row.pair_id}.pdb"
            if pred.exists():
                jobs.append((m, row.pair_id, pred, int(row.position)))
        rep = PAIRS / row.pair_id / "mut_replicate.pdb"
        if rep.exists():
            jobs.append(("experimental_replicate", row.pair_id, rep, int(row.position)))
    with Pool() as pool:
        rows = pool.map(score, jobs, chunksize=4)
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "metrics_per_pair.csv", index=False)
    print(df.groupby("method").agg(n=("pair_id", "size"), scored=("scored", "sum")).to_string())


if __name__ == "__main__":
    main()
