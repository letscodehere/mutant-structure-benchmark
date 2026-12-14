"""Sanity checks for the metrics: a structure compared with itself, or with a
rotated/translated copy of itself, must score perfectly."""
from pathlib import Path

import gemmi
import numpy as np
import pytest

from mutbench.metrics import evaluate

ROOT = Path(__file__).resolve().parents[1]
PAIR = ROOT / "data" / "processed" / "pairs" / "1ah7_A__2huc_A__E4G"


@pytest.fixture
def mutant():
    return PAIR / "mut_exp.pdb"


def test_self_comparison(mutant):
    m = evaluate(mutant, mutant, 4)
    assert m["global_ca_rmsd"] < 1e-3
    assert m["local_rmsd"] < 1e-3
    assert m["tm_score"] > 0.999


def test_rigid_body_invariance(mutant, tmp_path):
    st = gemmi.read_structure(str(mutant))
    rot = gemmi.Mat33([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    tr = gemmi.Transform(rot, gemmi.Vec3(10, -5, 3))
    for res in st[0][0]:
        for a in res:
            a.pos = gemmi.Position(tr.apply(a.pos))
    moved = tmp_path / "moved.pdb"
    st.write_pdb(str(moved))
    m = evaluate(moved, mutant, 4)
    assert m["global_ca_rmsd"] < 1e-3
    assert m["local_rmsd"] < 1e-3


def test_chi_detects_wrong_rotamer(tmp_path):
    """Rotating a Phe side chain by 120 degrees about chi1 must be flagged as wrong."""
    from mutbench.structure import chi_angles
    st = gemmi.read_structure(str(PAIR / "wt.pdb"))
    res = next(r for r in st[0][0] if r.name == "PHE")
    before = chi_angles(res)[0]
    ca, cb = np.array(res["CA"][0].pos.tolist()), np.array(res["CB"][0].pos.tolist())
    axis = (cb - ca) / np.linalg.norm(cb - ca)
    th = np.radians(120)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    R = np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K
    for a in res:
        if a.name not in ("N", "CA", "C", "O", "CB"):
            p = np.array(a.pos.tolist())
            a.pos = gemmi.Position(*(R @ (p - cb) + cb))
    after = chi_angles(res)[0]
    d = abs(before - after) % 360
    assert min(d, 360 - d) == pytest.approx(120, abs=1)
