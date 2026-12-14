"""Accuracy metrics: compare a predicted mutant structure with the experimental one.

All structures are numbered by SEQRES position, so residue i in the prediction
is residue i in the experiment. Only residues present in both are compared.

Metrics (lower is better, except TM-score and chi accuracy):
  global_ca_rmsd   CA RMSD after superimposing all common CA atoms (Angstrom)
  tm_score         TM-score from TM-align (0-1, 1 = identical), normalised by the
                   length of the experimental structure
  global_aa_rmsd   all heavy-atom RMSD in the same superposition (same atom rule as local_rmsd)
  local_rmsd       all heavy-atom RMSD of the "pocket" (every residue with an atom
                   within 8 A of the mutated side chain in the experimental
                   mutant), after superimposing the pocket backbone only.
                   For the mutated residue itself only N, CA, C, O, CB are
                   counted here (its side chain is scored separately below),
                   so every method - including "wild type unchanged" - is
                   scored on exactly the same atoms.
  site_sc_rmsd     side-chain RMSD of the mutated residue itself (CB onwards),
                   in the pocket superposition; symmetric atoms (e.g. OD1/OD2 of
                   Asp) are allowed to swap
  chi1_ok, chi12_ok
                   is chi1 (and chi2) of the mutated residue within 40 degrees
                   of the experimental value? (1/0; empty if the residue has no chi)
  pocket_chi1_acc  fraction of the other pocket residues whose chi1 is within
                   40 degrees: shows whether a method disturbed the neighbours
"""
from __future__ import annotations

import gemmi
import numpy as np
import tmtools

from .config import CHI_TOLERANCE, LOCAL_RADIUS
from .structure import (SIDECHAIN_ATOMS, SYMMETRIC_LAST_CHI, THREE_TO_ONE, chi_angles,
                        kabsch, rmsd)

SYMMETRIC_SWAPS = {
    "ASP": [("OD1", "OD2")], "GLU": [("OE1", "OE2")], "PHE": [("CD1", "CD2"), ("CE1", "CE2")],
    "TYR": [("CD1", "CD2"), ("CE1", "CE2")], "ARG": [("NH1", "NH2")], "VAL": [], "LEU": [],
}


def load(path) -> dict[int, gemmi.Residue]:
    st = gemmi.read_structure(str(path))
    st.remove_hydrogens()
    st.remove_alternative_conformations()
    out = {}
    for res in st[0][0]:
        if res.name in THREE_TO_ONE and res.find_atom("CA", "*") is not None:
            out.setdefault(res.seqid.num, res)
    return out


def _xyz(res, name):
    a = res.find_atom(name, "*")
    return None if a is None else np.array(a.pos.tolist())


def _paired_atoms(pred, exp, residues, skip_site=None):
    P, Q = [], []
    for i in residues:
        rp, re_ = pred[i], exp[i]
        same_type = rp.name == re_.name
        for a in re_:
            if not same_type and a.name not in ("N", "CA", "C", "O", "CB"):
                continue
            if skip_site is not None and i == skip_site and a.name not in ("N", "CA", "C", "O", "CB"):
                continue
            b = _xyz(rp, a.name)
            if b is not None:
                P.append(b)
                Q.append(np.array(a.pos.tolist()))
    return np.array(P), np.array(Q)


def angle_diff(a, b):
    d = abs(a - b) % 360
    return min(d, 360 - d)


def chi_errors(rp, re_):
    """Absolute chi differences (degrees); symmetric last chi folded to 0-90."""
    if rp.name != re_.name:
        return []
    cp, ce = chi_angles(rp), chi_angles(re_)
    out = []
    for k, (a, b) in enumerate(zip(cp, ce)):
        if a is None or b is None:
            out.append(None)
            continue
        d = angle_diff(a, b)
        if re_.name in SYMMETRIC_LAST_CHI and k == len(ce) - 1:
            d = min(d, 180 - d)
        out.append(d)
    return out


def evaluate(pred_path, exp_path, position: int) -> dict:
    pred, exp = load(pred_path), load(exp_path)
    common = sorted(set(pred) & set(exp))
    m = {"n_common": len(common), "coverage": len(common) / len(exp)}
    if position not in pred:
        m["site_present"] = False
        return m
    m["site_present"] = True
    m["site_type_correct"] = pred[position].name == exp[position].name

    # ---- global ----
    P = np.array([_xyz(pred[i], "CA") for i in common])
    Q = np.array([_xyz(exp[i], "CA") for i in common])
    R, t = kabsch(P, Q)
    m["global_ca_rmsd"] = rmsd(P @ R.T + t, Q)
    Pa, Qa = _paired_atoms(pred, exp, common, skip_site=position)
    m["global_aa_rmsd"] = rmsd(Pa @ R.T + t, Qa)
    seq_p = "".join(THREE_TO_ONE[pred[i].name] for i in sorted(pred))
    seq_e = "".join(THREE_TO_ONE[exp[i].name] for i in sorted(exp))
    ca_p = np.array([_xyz(pred[i], "CA") for i in sorted(pred)])
    ca_e = np.array([_xyz(exp[i], "CA") for i in sorted(exp)])
    m["tm_score"] = float(tmtools.tm_align(ca_p, ca_e, seq_p, seq_e).tm_norm_chain2)

    # ---- local pocket ----
    site = exp[position]
    site_atoms = [np.array(a.pos.tolist()) for a in site if a.name not in ("N", "C", "O")]
    pocket = []
    for i in common:
        xyz = np.array([a.pos.tolist() for a in exp[i]])
        dmin = min(np.linalg.norm(xyz - s, axis=1).min() for s in site_atoms)
        if dmin <= LOCAL_RADIUS:
            pocket.append(i)
    m["pocket_size"] = len(pocket)
    Pb, Qb = [], []
    for i in pocket:
        for name in ("N", "CA", "C", "O"):
            a, b = _xyz(pred[i], name), _xyz(exp[i], name)
            if a is not None and b is not None:
                Pb.append(a)
                Qb.append(b)
    Pb, Qb = np.array(Pb), np.array(Qb)
    Rl, tl = kabsch(Pb, Qb)
    m["local_bb_rmsd"] = rmsd(Pb @ Rl.T + tl, Qb)
    Pp, Qp = _paired_atoms(pred, exp, pocket, skip_site=position)
    m["local_rmsd"] = rmsd(Pp @ Rl.T + tl, Qp)

    # ---- mutated residue ----
    rp = pred[position]
    sc = [a for a in SIDECHAIN_ATOMS.get(site.name, [])]
    if m["site_type_correct"] and sc:
        pairs = [(n, _xyz(rp, n), _xyz(site, n)) for n in sc]
        if all(p is not None and q is not None for _, p, q in pairs):
            P1 = np.array([p for _, p, _ in pairs]) @ Rl.T + tl
            Q1 = np.array([q for _, _, q in pairs])
            best = rmsd(P1, Q1)
            names = [n for n, _, _ in pairs]
            for swaps in [SYMMETRIC_SWAPS.get(site.name, [])]:
                if swaps:
                    idx = list(range(len(names)))
                    for x, y in swaps:
                        ix, iy = names.index(x), names.index(y)
                        idx[ix], idx[iy] = iy, ix
                    best = min(best, rmsd(P1[idx], Q1))
            m["site_sc_rmsd"] = best
        errs = chi_errors(rp, site)
        if errs and errs[0] is not None:
            m["chi1_err"] = errs[0]
            m["chi1_ok"] = float(errs[0] <= CHI_TOLERANCE)
            if len(errs) > 1 and errs[1] is not None:
                m["chi12_ok"] = float(errs[0] <= CHI_TOLERANCE and errs[1] <= CHI_TOLERANCE)

    # ---- neighbours ----
    ok, n = 0, 0
    for i in pocket:
        if i == position:
            continue
        e = chi_errors(pred[i], exp[i])
        if e and e[0] is not None:
            n += 1
            ok += e[0] <= CHI_TOLERANCE
    m["pocket_chi1_acc"] = ok / n if n else np.nan
    return m
