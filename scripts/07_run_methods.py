"""Step 7: run the prediction methods on the benchmark pairs.

Usage:
  python scripts/07_run_methods.py --method faspr
  python scripts/07_run_methods.py --method openmm_md --shard 3/20    # run 1/20th of the pairs
  python scripts/07_run_methods.py --method all_fast                    # every method except MD

Predictions go to results/predictions/<method>/<pair_id>.pdb and a log row
per pair (runtime, success, extra info) to results/predictions/<method>/log.csv.
Existing predictions are skipped, so the script can be re-run safely.
AlphaFold 3 is not run here - see scripts/08_alphafold3_server.py.
"""
import argparse
import json
import sys
import time
import traceback
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import PROCESSED, RESULTS  # noqa: E402
from mutbench.methods import md, modeller_method, packers, simple  # noqa: E402

METHODS = {
    "wt_copy": simple.run_wt_copy,
    "pdbfixer": simple.run_pdbfixer,
    "faspr": packers.run_faspr,
    "evoef2": packers.run_evoef2,
    "modeller": modeller_method.run_modeller,
    "openmm_min": md.run_openmm_min,
    "openmm_md": md.run_openmm_md,
}
FAST = ["wt_copy", "pdbfixer", "faspr", "evoef2", "modeller", "openmm_min"]


def run_one(args):
    method, info = args
    pair_dir = PROCESSED / "pairs" / info["pair_id"]
    out_dir = RESULTS / "predictions" / method
    out = out_dir / f"{info['pair_id']}.pdb"
    if out.exists():
        return None
    t = time.time()
    try:
        extra = METHODS[method](pair_dir, info, out)
        ok, err = True, ""
    except Exception as e:  # noqa: BLE001
        extra, ok, err = {}, False, f"{type(e).__name__}: {e}"
        traceback.print_exc()
    return dict(pair_id=info["pair_id"], method=method, success=ok, error=err,
                runtime_s=round(time.time() - t, 2), extra=json.dumps(extra))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", required=True, help=f"one of {list(METHODS)} or all_fast")
    ap.add_argument("--shard", default="1/1", help="i/n: run only the i-th of n slices of the pairs")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--pair", default=None, help="run a single pair (pair_id) only")
    a = ap.parse_args()
    methods = FAST if a.method == "all_fast" else [a.method]
    bench = pd.read_csv(PROCESSED / "benchmark_pairs.csv")
    i, n = map(int, a.shard.split("/"))
    rows = bench.iloc[i - 1::n].to_dict("records")
    if a.pair:
        rows = bench[bench.pair_id == a.pair].to_dict("records")
    for method in methods:
        out_dir = RESULTS / "predictions" / method
        out_dir.mkdir(parents=True, exist_ok=True)
        jobs = [(method, r) for r in rows]
        if a.workers > 1:
            with Pool(a.workers) as pool:
                logs = [x for x in pool.imap_unordered(run_one, jobs) if x]
        else:
            logs = [x for x in map(run_one, jobs) if x]
        if logs:
            log_path = out_dir / (f"log_shard{i}of{n}.csv" if n > 1 else "log.csv")
            df = pd.DataFrame(logs)
            if log_path.exists():
                df = pd.concat([pd.read_csv(log_path), df])
            df.to_csv(log_path, index=False)
        n_ok = len(list(out_dir.glob("*.pdb")))
        print(f"{method:12s} predictions present: {n_ok}  (this run: {len(logs)} attempted, "
              f"{sum(not x['success'] for x in logs)} failed)")


if __name__ == "__main__":
    main()
