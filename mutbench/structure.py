"""Small helpers to read PDB/mmCIF chains with gemmi.

Residues are always indexed by their SEQRES position (1-based). Using the
SEQRES index (not the author residue number) means wild-type, mutant and
predicted structures can be matched residue-by-residue without alignment,
because the two sequences have the same length by construction.
"""
from __future__ import annotations

import gemmi
import numpy as np

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
ONE_TO_THREE = {v: k for k, v in THREE_TO_ONE.items()}

# Heavy side-chain atoms per residue type (used for completeness checks)
SIDECHAIN_ATOMS = {
    "ALA": ["CB"], "ARG": ["CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"], "ASN": ["CB", "CG", "OD1", "ND2"],
    "ASP": ["CB", "CG", "OD1", "OD2"], "CYS": ["CB", "SG"], "GLN": ["CB", "CG", "CD", "OE1", "NE2"],
    "GLU": ["CB", "CG", "CD", "OE1", "OE2"], "GLY": [], "HIS": ["CB", "CG", "ND1", "CD2", "CE1", "NE2"],
    "ILE": ["CB", "CG1", "CG2", "CD1"], "LEU": ["CB", "CG", "CD1", "CD2"],
    "LYS": ["CB", "CG", "CD", "CE", "NZ"], "MET": ["CB", "CG", "SD", "CE"],
    "PHE": ["CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"], "PRO": ["CB", "CG", "CD"],
    "SER": ["CB", "OG"], "THR": ["CB", "OG1", "CG2"],
    "TRP": ["CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"],
    "TYR": ["CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"], "VAL": ["CB", "CG1", "CG2"],
}
BACKBONE = ["N", "CA", "C", "O"]

# Side-chain dihedral definitions (chi1..chi4)
CHI_ATOMS = {
    "ARG": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"), ("CB", "CG", "CD", "NE"), ("CG", "CD", "NE", "CZ")],
    "ASN": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
    "ASP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
    "CYS": [("N", "CA", "CB", "SG")],
    "GLN": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"), ("CB", "CG", "CD", "OE1")],
    "GLU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"), ("CB", "CG", "CD", "OE1")],
    "HIS": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "ND1")],
    "ILE": [("N", "CA", "CB", "CG1"), ("CA", "CB", "CG1", "CD1")],
    "LEU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "LYS": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"), ("CB", "CG", "CD", "CE"), ("CG", "CD", "CE", "NZ")],
    "MET": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "SD"), ("CB", "CG", "SD", "CE")],
    "PHE": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "PRO": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD")],
    "SER": [("N", "CA", "CB", "OG")],
    "THR": [("N", "CA", "CB", "OG1")],
    "TRP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "TYR": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "VAL": [("N", "CA", "CB", "CG1")],
}
# Last chi angle of these residues is symmetric (flip by 180 gives same structure)
SYMMETRIC_LAST_CHI = {"ASP", "GLU", "PHE", "TYR"}


def read_structure(path) -> gemmi.Structure:
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    st.remove_hydrogens()
    st.remove_alternative_conformations()   # keep the first (A) conformer only
    st.remove_empty_chains()
    return st


def chain_residues(st: gemmi.Structure, chain_id: str, use_label_seq=True) -> dict[int, gemmi.Residue]:
    """Return {seqres_index: residue} for the polymer part of a chain (first model).

    For files without SEQRES information (e.g. predictions), residues are
    numbered by their order in the file when use_label_seq=False.
    """
    model = st[0]
    chain = model.find_chain(chain_id)
    if chain is None:
        raise KeyError(f"chain {chain_id} not found")
    out = {}
    poly = chain.get_polymer()
    for i, res in enumerate(poly, start=1):
        if res.het_flag == "H" and res.name not in THREE_TO_ONE and res.name != "MSE":
            continue
        idx = res.label_seq if (use_label_seq and res.label_seq is not None) else i
        if idx is not None and idx not in out:
            out[idx] = res
    return out


def atom_coords(res: gemmi.Residue) -> dict[str, np.ndarray]:
    return {a.name: np.array(a.pos.tolist()) for a in res}


def dihedral(p0, p1, p2, p3) -> float:
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    x = np.dot(v, w)
    y = np.dot(np.cross(b1n, v), w)
    return float(np.degrees(np.arctan2(y, x)))


def chi_angles(res: gemmi.Residue) -> list[float | None]:
    name = "MET" if res.name == "MSE" else res.name
    xyz = atom_coords(res)
    if name == "MET" and "SE" in xyz and "SD" not in xyz:
        xyz["SD"] = xyz["SE"]
    out = []
    for quad in CHI_ATOMS.get(name, []):
        if all(a in xyz for a in quad):
            out.append(dihedral(*[xyz[a] for a in quad]))
        else:
            out.append(None)
    return out


def kabsch(P: np.ndarray, Q: np.ndarray):
    """Rotation R and translation t that superpose P onto Q (least squares)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    t = qc - R @ pc
    return R, t


def rmsd(P, Q) -> float:
    return float(np.sqrt(((P - Q) ** 2).sum(1).mean()))
