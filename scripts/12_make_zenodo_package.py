"""Step 12: bundle the dataset and benchmark results for Zenodo.

Creates zenodo/mutant-structure-benchmark-data-v1.zip containing
  dataset/   full dataset table, benchmark table, QC table, filter counts,
             cleaned wild-type / mutant / replicate structures of the 100 pairs
  results/   every predicted structure, per-pair metrics, summary tables
  README.md  (zenodo/README_ZENODO.md)
plus a SHA-256 checksum file. Upload instructions: docs/ZENODO.md
"""
import hashlib
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import INTERIM, PROCESSED, RESULTS, ROOT  # noqa: E402

OUT = ROOT / "zenodo" / "mutant-structure-benchmark-data-v1.zip"


def main():
    OUT.parent.mkdir(exist_ok=True)
    files = []
    for p in sorted(PROCESSED.rglob("*")):
        if p.is_file():
            files.append((p, Path("dataset") / p.relative_to(PROCESSED)))
    for p in sorted(INTERIM.glob("*.csv")):
        files.append((p, Path("dataset") / "filtering" / p.name))
    for sub in ["predictions", "tables", "dataset_stats", "alphafold3_server_jobs"]:
        for p in sorted((RESULTS / sub).rglob("*")):
            if p.is_file():
                files.append((p, Path("results") / p.relative_to(RESULTS)))
    for p in [RESULTS / "metrics_per_pair.csv", RESULTS / "alphafold3_template_cutoffs.csv"]:
        if p.exists():
            files.append((p, Path("results") / p.name))
    files.append((ROOT / "zenodo" / "README_ZENODO.md", Path("README.md")))
    with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as zf:
        for src, arc in files:
            zf.write(src, Path("mutant-structure-benchmark-data") / arc)
    digest = hashlib.sha256(OUT.read_bytes()).hexdigest()
    (OUT.parent / "SHA256SUMS.txt").write_text(f"{digest}  {OUT.name}\n")
    print(f"{OUT} ({OUT.stat().st_size / 1e6:.1f} MB, {len(files)} files)\nsha256 {digest}")


if __name__ == "__main__":
    main()
