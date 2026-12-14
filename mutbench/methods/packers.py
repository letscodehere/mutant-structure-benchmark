"""Specialised mutant-building tools (open source).

faspr  : FASPR (Huang et al., Bioinformatics 2020) - a fast side-chain packer
         using the Dunbrack 2010 backbone-dependent rotamer library. We place
         the new residue type at the mutation site and let FASPR choose its
         rotamer; all other side chains are kept exactly as in the wild type.
evoef2 : EvoEF2 BuildMutant (Huang et al., Bioinformatics 2020) - a physics-
         and statistics-based energy function, similar in spirit to FoldX
         BuildModel. It mutates the residue and re-optimises the side chains of
         the mutated residue and its neighbours (10 rounds). The backbone is fixed.
"""
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import gemmi

from ..structure import THREE_TO_ONE

TOOLS = Path(os.environ.get("MUTBENCH_TOOLS", "/opt/tools"))
FASPR = TOOLS / "FASPR" / "FASPR"
EVOEF2 = TOOLS / "EvoEF2" / "EvoEF2"


def run_faspr(pair_dir: Path, info: dict, out_pdb: Path) -> dict:
    st = gemmi.read_structure(str(pair_dir / "wt.pdb"))
    pos = int(info["position"])
    seq = []
    for res in st[0]["A"]:
        if res.seqid.num == pos:
            seq.append(info["mut_aa"].upper())          # repack only this residue
        else:
            seq.append(THREE_TO_ONE[res.name].lower())  # keep wild-type conformation
    with tempfile.TemporaryDirectory() as tmp:
        seq_file = Path(tmp) / "seq.txt"
        seq_file.write_text("".join(seq) + "\n")
        subprocess.run([str(FASPR), "-i", str(pair_dir / "wt.pdb"), "-o", str(out_pdb), "-s", str(seq_file)],
                       check=True, capture_output=True, cwd=FASPR.parent)
    if not out_pdb.exists():
        raise RuntimeError("FASPR wrote no output")
    return {}


def run_evoef2(pair_dir: Path, info: dict, out_pdb: Path) -> dict:
    pos = int(info["position"])
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        shutil.copy(pair_dir / "wt.pdb", tmp / "wt.pdb")
        (tmp / "mutants.txt").write_text(f"{info['wt_aa']}A{pos}{info['mut_aa']};\n")
        subprocess.run([str(EVOEF2), "--command=BuildMutant", "--pdb=wt.pdb", "--mutant_file=mutants.txt"],
                       check=True, capture_output=True, cwd=tmp)
        shutil.copy(tmp / "wt_Model_0001.pdb", out_pdb)
    return {}
