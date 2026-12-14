"""Reference and simple-substitution methods.

wt_copy   : returns the wild-type structure unchanged. Not a real predictor;
            it shows how close the wild type already is to the mutant, so
            every other method can be judged against "doing nothing".
pdbfixer  : naive mutagenesis. PDBFixer (OpenMM project) deletes the old side
            chain and attaches the new one from an ideal-geometry template,
            without any optimisation. This is the simplest possible way to
            build a mutant and the starting point of the OpenMM methods.
"""
import shutil
from pathlib import Path

from openmm.app import PDBFile
from pdbfixer import PDBFixer

from ..structure import ONE_TO_THREE


def run_wt_copy(pair_dir: Path, info: dict, out_pdb: Path) -> dict:
    shutil.copy(pair_dir / "wt.pdb", out_pdb)
    return {}


def build_pdbfixer_mutant(pair_dir: Path, info: dict, add_hydrogens=False) -> PDBFixer:
    fixer = PDBFixer(filename=str(pair_dir / "wt.pdb"))
    fixer.findMissingResidues()
    fixer.missingResidues = {}          # do not build unobserved loops
    mutation = f"{ONE_TO_THREE[info['wt_aa']]}-{int(info['position'])}-{ONE_TO_THREE[info['mut_aa']]}"
    fixer.applyMutations([mutation], "A")
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()             # builds the new side chain (and any missing atoms)
    if add_hydrogens:
        fixer.addMissingHydrogens(7.0)
    return fixer


def run_pdbfixer(pair_dir: Path, info: dict, out_pdb: Path) -> dict:
    fixer = build_pdbfixer_mutant(pair_dir, info)
    with open(out_pdb, "w") as fh:
        PDBFile.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)
    return {}
