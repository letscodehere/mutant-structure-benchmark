"""Step 8: AlphaFold 3 via the AlphaFold Server (manual upload, free account).

  python scripts/08_alphafold3_server.py prepare
      -> writes results/alphafold3_server_jobs/af3_server_batch_XX.json
         (20 jobs per file) and a one-job TEST file.

  (upload the files at https://alphafoldserver.com, run the jobs, download
   each finished job as a .zip into results/alphafold3_server_downloads/)

  python scripts/08_alphafold3_server.py import
      -> copies model 0 of every finished job to results/predictions/alphafold3/
See docs/ALPHAFOLD3.md for step-by-step instructions.
"""
import sys
from datetime import datetime, timedelta
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import PROCESSED, RAW, RESULTS  # noqa: E402
from mutbench.methods import alphafold3  # noqa: E402

JOBS = RESULTS / "alphafold3_server_jobs"
DOWNLOADS = RESULTS / "alphafold3_server_downloads"


def template_cutoffs(bench):
    """Day before the earliest deposition of any PDB entry with the mutant sequence."""
    dep = {}
    with open(RAW / "entries.idx", encoding="latin-1") as fh:
        for line in fh.readlines()[2:]:
            f = line.split("\t")
            if len(f) > 2:
                try:
                    dep[f[0].lower()] = datetime.strptime(f[2], "%m/%d/%y")
                except ValueError:
                    pass
    out = {}
    for row in bench.itertuples():
        first = min(dep[e.split("_")[0]] for e in row.mut_entries.split(";") if e.split("_")[0] in dep)
        out[row.pair_id] = (first - timedelta(days=1)).strftime("%Y-%m-%d")
    return out


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "prepare"
    bench = pd.read_csv(PROCESSED / "benchmark_pairs.csv")
    pair_ids = bench.pair_id.tolist()
    if cmd == "prepare":
        cutoffs = template_cutoffs(bench)
        pd.Series(cutoffs, name="max_template_date").to_csv(JOBS.parent / "alphafold3_template_cutoffs.csv",
                                                            index_label="pair_id")
        files = alphafold3.prepare_jobs(PROCESSED / "pairs", pair_ids, cutoffs, JOBS)
        print(f"wrote {len(files)} batch files with {len(pair_ids)} jobs to {JOBS}")
    elif cmd == "import":
        DOWNLOADS.mkdir(parents=True, exist_ok=True)
        found = alphafold3.import_results(DOWNLOADS, pair_ids, RESULTS / "predictions" / "alphafold3")
        print(f"imported {len(found)} / {len(pair_ids)} AlphaFold 3 models")
        missing = sorted(set(pair_ids) - set(found))
        if missing:
            print("still missing:", len(missing))
    else:
        sys.exit("usage: 08_alphafold3_server.py prepare|import")


if __name__ == "__main__":
    main()
