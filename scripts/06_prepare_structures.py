"""Step 6: write clean, consistently numbered input and reference files.

For every benchmark pair, in data/processed/pairs/<pair_id>/:
  wt.pdb            wild-type chain = the INPUT given to every method
  mut_exp.pdb       experimental mutant chain = the REFERENCE ("ground truth")
  mut_replicate.pdb another experimental structure of the same mutant
                    sequence, if one exists (used to estimate experimental noise)
  wt_template.cif   wild-type chain as mmCIF with full sequence (AlphaFold 3 template)
  mut.fasta / wt.fasta   full SEQRES sequences

Cleaning rules (identical for all files):
  * one chain, renamed to "A", first model, first alternate conformation;
  * waters, ligands, ions and hydrogens removed;
  * selenomethionine (MSE) converted to methionine; other modified residues removed;
  * residues with an incomplete backbone (missing N, CA, C or O) removed;
  * residues renumbered by their SEQRES position (1..N), so residue i in every
    file - input, reference and every prediction - is the same residue.
"""
import sys
import urllib.request
from pathlib import Path

import gemmi
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import PROCESSED, RAW, SNAPSHOT_URL  # noqa: E402
from mutbench.structure import THREE_TO_ONE  # noqa: E402

CIF_DIR = RAW / "mmCIF"
PAIRS = PROCESSED / "pairs"


def get_cif(pdb_id):
    path = CIF_DIR / f"{pdb_id}.cif.gz"
    if not path.exists():
        url = f"{SNAPSHOT_URL}/data/structures/divided/mmCIF/{pdb_id[1:3]}/{pdb_id}.cif.gz"
        urllib.request.urlretrieve(url, path)
    return path


def clean_chain(pdb_id, chain_id) -> gemmi.Structure:
    st = gemmi.read_structure(str(get_cif(pdb_id)))
    st.setup_entities()
    st.remove_hydrogens()
    st.remove_alternative_conformations()
    while len(st) > 1:
        del st[1]
    model = st[0]
    for ch in list(model):
        if ch.name != chain_id:
            model.remove_chain(ch.name)
    ch = model[0]
    # keep only polymer residues of the chain, numbered by SEQRES position
    keep = gemmi.Chain("A")
    for res in ch:
        if res.label_seq is None or res.entity_type != gemmi.EntityType.Polymer:
            continue
        if res.name == "MSE":
            res.name = "MET"
            res.het_flag = "A"
            for a in res:
                if a.name == "SE":
                    a.name, a.element = "SD", gemmi.Element("S")
        if res.name not in THREE_TO_ONE:
            continue
        if any(res.find_atom(a, "*") is None for a in ("N", "CA", "C", "O")):
            continue                      # incomplete backbone: treat residue as unobserved
        r = res.clone()
        r.seqid = gemmi.SeqId(res.label_seq, " ")
        r.label_seq = res.label_seq
        r.subchain = "A"
        keep.add_residue(r)
    for name in [c.name for c in model]:
        model.remove_chain(name)
    model.add_chain(keep)
    st.remove_empty_chains()
    return st


def write_pdb(st: gemmi.Structure, path: Path):
    """Plain PDB with only ATOM/TER/END records (no ANISOU, no crystal cell)."""
    text = st.make_pdb_string(gemmi.PdbWriteOptions(minimal=True))
    lines = [ln for ln in text.splitlines() if ln.startswith(("ATOM", "HETATM", "TER"))]
    path.write_text("\n".join(lines) + "\nEND\n")


def write_template_cif(st: gemmi.Structure, seq: str, path: Path):
    """mmCIF with the full sequence in _entity_poly_seq (needed by AlphaFold Server templates)."""
    st = st.clone()
    ent = gemmi.Entity("1")
    ent.entity_type = gemmi.EntityType.Polymer
    ent.polymer_type = gemmi.PolymerType.PeptideL
    ent.full_sequence = [gemmi.expand_one_letter(c, gemmi.ResidueKind.AA) for c in seq]
    ent.subchains = ["A"]
    st.entities.clear()
    st.entities.append(ent)
    for res in st[0]["A"]:
        res.entity_id = "1"
    st.setup_entities()
    doc = st.make_mmcif_document()
    doc.write_file(str(path))


def best_replicate(entries: str, exclude: str, resolution: dict):
    """Another entry (not the reference itself) with exactly the same mutant sequence."""
    options = []
    for e in entries.split(";"):
        pdb, ch = e.split("_", 1)
        if pdb == exclude:
            continue
        options.append((resolution.get(pdb, 99.0), pdb, ch))
    return min(options) if options else None


def read_resolution():
    res = {}
    with open(RAW / "entries.idx", encoding="latin-1") as fh:
        for line in fh.readlines()[2:]:
            f = line.rstrip("\n").split("\t")
            try:
                res[f[0].lower()] = float(f[6].split(",")[0])
            except (IndexError, ValueError):
                pass
    return res


def main():
    bench = pd.read_csv(PROCESSED / "benchmark_pairs.csv")
    resolution = read_resolution()
    rep_rows = []
    for row in bench.itertuples():
        out = PAIRS / row.pair_id
        out.mkdir(parents=True, exist_ok=True)
        wt = clean_chain(row.wt_pdb, row.wt_chain)
        mut = clean_chain(row.mut_pdb, row.mut_chain)
        write_pdb(wt, out / "wt.pdb")
        write_pdb(mut, out / "mut_exp.pdb")
        mut_seq = row.wt_sequence[: row.position - 1] + row.mut_aa + row.wt_sequence[row.position:]
        (out / "wt.fasta").write_text(f">{row.pair_id}_wt\n{row.wt_sequence}\n")
        (out / "mut.fasta").write_text(f">{row.pair_id}_mut\n{mut_seq}\n")
        write_template_cif(wt, row.wt_sequence, out / "wt_template.cif")
        rep = best_replicate(row.mut_entries, row.mut_pdb, resolution)
        if rep is not None:
            try:
                rst = clean_chain(rep[1], rep[2])
                if len(rst[0]) == 0 or len(rst[0][0]) < 0.9 * row.length:
                    raise ValueError("replicate chain missing or under 90% modelled")
                write_pdb(rst, out / "mut_replicate.pdb")
                rep_rows.append(dict(pair_id=row.pair_id, replicate=f"{rep[1]}_{rep[2]}", resolution=rep[0]))
            except Exception as e:  # noqa: BLE001
                print("replicate failed", row.pair_id, rep, e)
    pd.DataFrame(rep_rows).to_csv(PROCESSED / "mutant_replicates.csv", index=False)
    print(f"prepared {len(bench)} pairs; {len(rep_rows)} have an experimental replicate of the mutant")


if __name__ == "__main__":
    main()
