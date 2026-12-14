"""Merge predictions downloaded from the GitHub Actions workflow (run_md.yml).

Usage: python scripts/collect_actions_artifacts.py <folder with downloaded artifact zips or folders>
Every *.pdb is copied to results/predictions/<method>/ and the shard logs are kept.
"""
import shutil
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import RESULTS  # noqa: E402


def main(folder):
    folder = Path(folder)
    for z in folder.glob("*.zip"):
        target = folder / z.stem
        with zipfile.ZipFile(z) as zf:
            zf.extractall(target)
    n = 0
    for d in folder.iterdir():
        if not d.is_dir():
            continue
        method = d.name.split("-shard-")[0]
        out = RESULTS / "predictions" / method
        out.mkdir(parents=True, exist_ok=True)
        for f in d.rglob("*"):
            if f.suffix in (".pdb", ".csv"):
                shutil.copy(f, out / f.name)
                n += f.suffix == ".pdb"
    print(f"copied {n} predicted structures")


if __name__ == "__main__":
    main(sys.argv[1])
