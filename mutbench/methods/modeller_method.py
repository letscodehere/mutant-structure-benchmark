"""Wrapper that calls modeller_run.py with MODELLER's Python interpreter.

MODELLER is distributed through its own conda channel (salilab) and needs a
licence key in the KEY_MODELLER environment variable at install time. Set
MODELLER_PYTHON to that environment's python (default: /opt/modenv/bin/python).
"""
import os
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODELLER_PYTHON = os.environ.get("MODELLER_PYTHON", "/opt/modenv/bin/python")


def run_modeller(pair_dir: Path, info: dict, out_pdb: Path) -> dict:
    mut_seq = (pair_dir / "mut.fasta").read_text().split("\n")[1].strip()
    p = subprocess.run([MODELLER_PYTHON, "-I", str(HERE / "modeller_run.py"), str(pair_dir), mut_seq, str(out_pdb)],
                       check=True, capture_output=True, text=True)
    best = [ln for ln in p.stdout.splitlines() if ln.startswith("best=")]
    return {"modeller_best": best[-1] if best else ""}
