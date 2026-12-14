"""Step 1: download the PDB index files from a frozen, dated snapshot.

Files:
  pdb_seqres.txt.gz   - SEQRES sequence of every chain in the PDB
  entries.idx         - one line per entry: method and resolution
  pdb_entry_type.txt  - protein / nucleic acid, diffraction / NMR / EM
"""
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import RAW, SNAPSHOT_URL  # noqa: E402

FILES = {
    "pdb_seqres.txt.gz": f"{SNAPSHOT_URL}/derived_data/pdb_seqres.txt.gz",
    "entries.idx": f"{SNAPSHOT_URL}/derived_data/index/entries.idx",
    "pdb_entry_type.txt": f"{SNAPSHOT_URL}/derived_data/pdb_entry_type.txt",
}


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    for name, url in FILES.items():
        out = RAW / name
        if out.exists():
            print(f"[skip] {name} already present")
            continue
        print(f"[get ] {url}")
        urllib.request.urlretrieve(url, out)


if __name__ == "__main__":
    main()
