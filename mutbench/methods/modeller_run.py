"""MODELLER comparative modelling of the mutant (run with MODELLER's own Python).

Input : the wild-type structure (template) and the full mutant sequence (target).
Method: standard MODELLER 'automodel' (Sali & Blundell 1993). The target-template
        alignment is trivial (same length, one substitution); residues missing in
        the wild-type crystal structure are aligned to gaps, so MODELLER builds them.
        5 models are built with the default optimisation schedule, and the one
        with the lowest DOPE score is kept (standard practice).
Usage : python modeller_run.py <pair_dir> <mutant_sequence> <out_pdb>
Needs : MODELLER >= 10 with a licence key (free for academic use).
"""
import os
import shutil
import sys
import tempfile
from pathlib import Path

from modeller import Environ, log
from modeller.automodel import AutoModel, assess

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
N_MODELS = 5


def template_alignment_string(wt_pdb: Path, length: int) -> tuple[str, int, int]:
    """Template sequence with '-' at SEQRES positions that have no coordinates."""
    seen = {}
    for line in wt_pdb.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            seen[int(line[22:26])] = THREE_TO_ONE[line[17:20]]
    s = "".join(seen.get(i, "-") for i in range(1, length + 1))
    return s, min(seen), max(seen)


def main(pair_dir, mut_seq, out_pdb):
    pair_dir, out_pdb = Path(pair_dir).resolve(), Path(out_pdb).resolve()
    log.none()
    tmpl, _, _ = template_alignment_string(pair_dir / "wt.pdb", len(mut_seq))
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        shutil.copy(pair_dir / "wt.pdb", tmp / "wt.pdb")
        (tmp / "aln.pir").write_text(
            f">P1;wt\nstructureX:wt:FIRST:A:LAST:A::::\n{tmpl}*\n"
            f">P1;mut\nsequence:mut:1:A:{len(mut_seq)}:A::::\n{mut_seq}*\n")
        os.chdir(tmp)
        env = Environ(rand_seed=-2027)
        env.io.atom_files_directory = [str(tmp)]
        a = AutoModel(env, alnfile="aln.pir", knowns="wt", sequence="mut", assess_methods=(assess.DOPE,))
        a.starting_model, a.ending_model = 1, N_MODELS
        a.make()
        ok = [m for m in a.outputs if m["failure"] is None]
        best = min(ok, key=lambda m: m["DOPE score"])
        shutil.copy(tmp / best["name"], out_pdb)
        print(f"best={best['name']} DOPE={best['DOPE score']:.1f}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
