"""Step 3: download the mmCIF file of every entry that appears in a candidate pair.

Files come from the same frozen PDB snapshot as the index files. Each file is
checked by decompressing it; broken downloads are retried.
"""
import gzip
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import INTERIM, RAW, SNAPSHOT_URL  # noqa: E402

OUT = RAW / "mmCIF"


def valid(path: Path) -> bool:
    try:
        with gzip.open(path) as fh:
            while fh.read(1 << 20):
                pass
        return True
    except Exception:  # noqa: BLE001
        return False


def fetch(pdb_id: str) -> str:
    path = OUT / f"{pdb_id}.cif.gz"
    if path.exists() and valid(path):
        return "cached"
    url = f"{SNAPSHOT_URL}/data/structures/divided/mmCIF/{pdb_id[1:3]}/{pdb_id}.cif.gz"
    for attempt in range(5):
        try:
            urllib.request.urlretrieve(url, path)
            if valid(path):
                return "downloaded"
        except Exception:  # noqa: BLE001
            pass
        time.sleep(2 * (attempt + 1))
    return "failed"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cand = pd.read_csv(INTERIM / "candidate_pairs.csv")
    ids = sorted(set(cand.pdbA) | set(cand.pdbB))
    with ThreadPoolExecutor(16) as ex:
        status = list(ex.map(fetch, ids))
    print(pd.Series(status).value_counts().to_string())


if __name__ == "__main__":
    main()
