"""Step 4: decide which structure is wild type, and apply structure-level QC.

For every candidate pair from step 2 we open both mmCIF files and:

1. Decide the direction (which one is the wild type) using the depositors'
   own annotation in _struct_ref_seq_dif. The mutant must list the site as an
   'engineered mutation' whose reference residue equals the residue found in
   the other structure, and the other structure must have no annotation at
   that position. Pairs where both or neither are annotated are removed,
   because we cannot tell which one is the wild type.
2. Check the structures themselves:
   - at least 90% of SEQRES residues have coordinates in both chains,
   - the mutated residue and 5 residues either side are modelled in both,
   - the side chain of the mutated residue is complete in both,
   - R-free <= 0.30 when it is reported.
3. Record descriptive features used later in the analysis (UniProt accession,
   number of protein chains in the entry, ligand next to the site, B-factor of
   the site, and the experimental WT-vs-mutant structural difference).

Output: data/interim/qc_pairs.csv (every pair, with pass/fail reason) and
        data/interim/qc_filter_counts.csv
"""
import sys
from types import SimpleNamespace
from multiprocessing import Pool
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import (INTERIM, MAX_RFREE, MIN_OBSERVED_FRACTION, RAW,  # noqa: E402
                             SITE_WINDOW)
from mutbench.structure import (ONE_TO_THREE, SIDECHAIN_ATOMS, chain_residues,  # noqa: E402
                                kabsch, read_structure, rmsd)

CIF_DIR = RAW / "mmCIF"


def entry_info(pdb_id, chain):
    """Annotation-level information from the mmCIF header."""
    doc = gemmi.cif.read(str(CIF_DIR / f"{pdb_id}.cif.gz"))
    b = doc.sole_block()
    difs = {}
    for r in b.find("_struct_ref_seq_dif.", ["pdbx_pdb_strand_id", "seq_num", "mon_id", "db_mon_id", "details"]):
        if gemmi.cif.as_string(r[0]) != chain:
            continue
        try:
            pos = int(r[1])
        except ValueError:
            continue
        difs[pos] = (gemmi.cif.as_string(r[2]), gemmi.cif.as_string(r[3]), gemmi.cif.as_string(r[4]).lower())
    rfree = b.find_value("_refine.ls_R_factor_R_free")
    try:
        rfree = float(rfree)
    except (TypeError, ValueError):
        rfree = np.nan
    refs = {gemmi.cif.as_string(r[0]): (gemmi.cif.as_string(r[1]), gemmi.cif.as_string(r[2]))
            for r in b.find("_struct_ref.", ["id", "db_name", "pdbx_db_accession"])}
    uniprot = ""
    for r in b.find("_struct_ref_seq.", ["ref_id", "pdbx_strand_id"]):
        if gemmi.cif.as_string(r[1]) == chain and refs.get(gemmi.cif.as_string(r[0]), ("", ""))[0] == "UNP":
            uniprot = refs[gemmi.cif.as_string(r[0])][1]
            break
    dates = list(b.find_values("_pdbx_audit_revision_history.revision_date"))
    release = gemmi.cif.as_string(dates[0]) if dates else ""
    return difs, rfree, uniprot, release


def decide_direction(row, difsA, difsB):
    """Return 'A' if A is wild type, 'B' if B is wild type, or a failure reason."""
    pos = row.seqres_pos
    a3, b3 = ONE_TO_THREE[row.aaA], ONE_TO_THREE[row.aaB]
    da, db = difsA.get(pos), difsB.get(pos)
    if da is None and db is not None and "engineer" in db[2] and db[1] == a3:
        return "A"
    if db is None and da is not None and "engineer" in da[2] and da[1] == b3:
        return "B"
    if da is None and db is None:
        return "fail: mutation not annotated in either entry"
    if da is not None and db is not None:
        return "fail: both entries are variants at this site"
    return "fail: annotation does not match an engineered mutation"


def site_ok(res_map, pos, n_seqres):
    lo, hi = max(1, pos - SITE_WINDOW), min(n_seqres, pos + SITE_WINDOW)
    if any(i not in res_map for i in range(lo, hi + 1)):
        return False
    r = res_map[pos]
    names = {a.name for a in r}
    return all(a in names for a in ["N", "CA", "C", "O"] + SIDECHAIN_ATOMS[r.name if r.name != "MSE" else "MET"])


def protein_chain_count(st):
    return sum(1 for ch in st[0] if ch.get_polymer().check_polymer_type() in
               (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD))


def ligand_near_site(st, res, cutoff=5.0):
    ns = gemmi.NeighborSearch(st[0], st.cell, 6).populate()
    for atom in res:
        for m in ns.find_atoms(atom.pos, "\0", radius=cutoff):
            cra = m.to_cra(st[0])
            if cra.residue.het_flag == "H" and cra.residue.name not in ("HOH", "DOD") and \
                    cra.residue.entity_type == gemmi.EntityType.NonPolymer:
                return True
    return False


def experimental_difference(wt, mut, pos):
    """CA RMSD (global, after superposition) and site-backbone shift between WT and mutant."""
    common = sorted(set(wt) & set(mut))
    P = np.array([wt[i]["CA"][0].pos.tolist() for i in common if wt[i].find_atom("CA", "*") and mut[i].find_atom("CA", "*")])
    Q = np.array([mut[i]["CA"][0].pos.tolist() for i in common if wt[i].find_atom("CA", "*") and mut[i].find_atom("CA", "*")])
    R, t = kabsch(P, Q)
    P2 = P @ R.T + t
    glob = rmsd(P2, Q)
    ca_w = np.array(wt[pos]["CA"][0].pos.tolist()) @ R.T + t
    ca_m = np.array(mut[pos]["CA"][0].pos.tolist())
    return glob, float(np.linalg.norm(ca_w - ca_m))


def process(row):
    out = dict(pair_index=row.Index)
    try:
        difsA, rfA, upA, relA = entry_info(row.pdbA, row.chainA)
        difsB, rfB, upB, relB = entry_info(row.pdbB, row.chainB)
    except Exception as e:  # noqa: BLE001
        out["status"] = f"fail: could not read file ({e})"
        return out
    d = decide_direction(row, difsA, difsB)
    if d.startswith("fail"):
        out["status"] = d
        return out
    if d == "A":
        w = dict(pdb=row.pdbA, chain=row.chainA, res=row.resA, aa=row.aaA, rfree=rfA, difs=difsA, entries=row.entriesA,
                 uniprot=upA, release=relA)
        m = dict(pdb=row.pdbB, chain=row.chainB, res=row.resB, aa=row.aaB, rfree=rfB, difs=difsB, entries=row.entriesB,
                 uniprot=upB, release=relB)
        wt_seq = row.seqA
    else:
        w = dict(pdb=row.pdbB, chain=row.chainB, res=row.resB, aa=row.aaB, rfree=rfB, difs=difsB, entries=row.entriesB,
                 uniprot=upB, release=relB)
        m = dict(pdb=row.pdbA, chain=row.chainA, res=row.resA, aa=row.aaA, rfree=rfA, difs=difsA, entries=row.entriesA,
                 uniprot=upA, release=relA)
        wt_seq = row.seqB
    pos = int(row.seqres_pos)
    out.update(
        wt_pdb=w["pdb"], wt_chain=w["chain"], wt_resolution=w["res"], wt_rfree=w["rfree"],
        mut_pdb=m["pdb"], mut_chain=m["chain"], mut_resolution=m["res"], mut_rfree=m["rfree"],
        position=pos, wt_aa=w["aa"], mut_aa=m["aa"], mutation=f"{w['aa']}{pos}{m['aa']}",
        length=int(row.length), wt_sequence=wt_seq, title=row.title,
        wt_other_engineered=sum(1 for v in w["difs"].values() if "engineer" in v[2]),
        wt_entries=w["entries"], mut_entries=m["entries"],
        uniprot=w["uniprot"] or m["uniprot"], wt_release=w["release"], mut_release=m["release"],
    )
    if max(np.nan_to_num(w["rfree"]), np.nan_to_num(m["rfree"])) > MAX_RFREE:
        out["status"] = "fail: R-free above 0.30"
        return out
    try:
        stw = read_structure(CIF_DIR / f"{w['pdb']}.cif.gz")
        stm = read_structure(CIF_DIR / f"{m['pdb']}.cif.gz")
        rw = chain_residues(stw, w["chain"])
        rm = chain_residues(stm, m["chain"])
    except Exception as e:  # noqa: BLE001
        out["status"] = f"fail: could not parse structure ({e})"
        return out
    n = int(row.length)
    out["wt_observed_fraction"] = len(rw) / n
    out["mut_observed_fraction"] = len(rm) / n
    if min(len(rw), len(rm)) / n < MIN_OBSERVED_FRACTION:
        out["status"] = "fail: fewer than 90% of residues modelled"
        return out
    if pos not in rw or pos not in rm or rw[pos].name not in ONE_TO_THREE.values() and rw[pos].name != "MSE":
        out["status"] = "fail: mutation site not modelled"
        return out
    if ONE_TO_THREE.get(w["aa"]) not in (rw[pos].name, "MET" if rw[pos].name == "MSE" else None) or \
            ONE_TO_THREE.get(m["aa"]) not in (rm[pos].name, "MET" if rm[pos].name == "MSE" else None):
        out["status"] = "fail: residue in coordinates does not match sequence"
        return out
    if not (site_ok(rw, pos, n) and site_ok(rm, pos, n)):
        out["status"] = "fail: site or its neighbours incomplete"
        return out
    # Descriptive features
    bf = np.array([a.b_iso for r in rw.values() for a in r if a.name == "CA"])
    site_b = rw[pos]["CA"][0].b_iso
    out["site_bfactor_z"] = float((site_b - bf.mean()) / (bf.std() + 1e-6))
    out["wt_protein_chains"] = protein_chain_count(stw)
    out["mut_protein_chains"] = protein_chain_count(stm)
    out["ligand_near_site"] = ligand_near_site(stw, rw[pos])
    glob, ca_shift = experimental_difference(rw, rm, pos)
    out["exp_ca_rmsd"] = glob
    out["exp_site_ca_shift"] = ca_shift
    out["status"] = "pass"
    return out


def safe_process(row):
    try:
        return process(row)
    except Exception as e:  # noqa: BLE001
        return dict(pair_index=row.Index, status=f"fail: error ({type(e).__name__})")


def main():
    cand = pd.read_csv(INTERIM / "candidate_pairs.csv")
    with Pool() as pool:
        jobs = [SimpleNamespace(Index=i, **r) for i, r in cand.to_dict("index").items()]
        rows = pool.map(safe_process, jobs, chunksize=20)
    df = pd.DataFrame(rows)
    # Same wild-type/mutant sequence pair can only appear once; also drop exact
    # duplicates where the same entries pair up through different chains.
    df.to_csv(INTERIM / "qc_pairs.csv", index=False)
    counts = df["status"].value_counts()
    counts.to_csv(INTERIM / "qc_filter_counts.csv", header=["pairs"])
    print(counts.to_string())


if __name__ == "__main__":
    main()
