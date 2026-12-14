"""AlphaFold 3 through the AlphaFold Server (https://alphafoldserver.com).

The AlphaFold 3 weights are only released to researchers on request and need a
GPU, so we use Google DeepMind's free AlphaFold Server, which runs the same
AlphaFold 3 model. It accepts jobs as JSON files (up to 100 jobs per file).

Input given to AlphaFold 3 for each pair:
  * the full mutant sequence;
  * the wild-type crystal structure as a custom structural template
    (`templates` field), mapped residue-by-residue onto the mutant sequence.
    This matches the task definition: "wild-type structure + mutation" in,
    mutant structure out.
  * the server's own PDB template search stays on, but is limited by
    maxTemplateDate to structures released BEFORE the first deposition of the
    mutant sequence, so AlphaFold 3 cannot copy the answer from a template.
    (AlphaFold 3's training data, PDB up to 30 Sep 2021, may still contain
    older mutant structures; the analysis reports results separately for
    mutants released after that date.)
  * a fixed model seed for reproducibility.

prepare_jobs() writes the JSON batches; import_results() copies model 0
(AlphaFold's top-ranked model) of each downloaded job into the predictions folder.
"""
import json
import re
import zipfile
from pathlib import Path

import gemmi

SEED = "2027"


def job_name(pair_id: str) -> str:
    return f"mutbench_{pair_id}".lower()


SERVER_MAX_TEMPLATE_DATE = "2025-02-03"   # latest date the server accepts


def build_job(pair_dir: Path, pair_id: str, max_template_date: str, with_template: bool = True) -> dict:
    mut_seq = (pair_dir / "mut.fasta").read_text().split("\n")[1].strip()
    chain = {"sequence": mut_seq, "count": 1, "useStructureTemplate": True,
             "maxTemplateDate": min(max_template_date, SERVER_MAX_TEMPLATE_DATE)}
    if with_template:
        st = gemmi.read_structure(str(pair_dir / "wt.pdb"))
        observed = sorted(r.seqid.num for r in st[0]["A"])
        chain["templates"] = [{
            "mmcif": (pair_dir / "wt_template.cif").read_text(),
            "queryIndices": [i - 1 for i in observed],     # 0-based positions in mutant sequence
            "templateIndices": [i - 1 for i in observed],  # 0-based positions in template sequence
        }]
    return {"name": job_name(pair_id), "modelSeeds": [SEED],
            "sequences": [{"proteinChain": chain}], "dialect": "alphafoldserver", "version": 1}


def prepare_jobs(pairs_root: Path, pair_ids: list[str], cutoffs: dict, out_dir: Path, batch_size: int = 20):
    """cutoffs: pair_id -> latest allowed template date (YYYY-MM-DD)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    jobs = [build_job(pairs_root / p, p, cutoffs[p]) for p in pair_ids]
    files = []
    for k in range(0, len(jobs), batch_size):
        path = out_dir / f"af3_server_batch_{k // batch_size + 1:02d}.json"
        path.write_text(json.dumps(jobs[k:k + batch_size], indent=1))
        files.append(path)
    # a single-job file to test the upload first
    (out_dir / "af3_server_TEST_single_job.json").write_text(json.dumps(jobs[:1], indent=1))
    return files


def import_results(download_dir: Path, pair_ids: list[str], pred_dir: Path) -> list[str]:
    """Find fold_<job>_model_0.cif in downloaded zips/folders and convert to PDB."""
    pred_dir.mkdir(parents=True, exist_ok=True)
    # the server lower-cases job names and may replace punctuation, so compare letters/digits only
    def norm(x):
        return re.sub("[^a-z0-9]", "", x.lower())

    wanted = {norm(f"fold_{job_name(p)}_model_0.cif"): p for p in pair_ids}
    found = {}
    for z in list(download_dir.rglob("*.zip")):
        with zipfile.ZipFile(z) as zf:
            for name in zf.namelist():
                pid = wanted.get(norm(Path(name).name))
                if pid and pid not in found:
                    _cif_to_pdb(zf.read(name).decode(), pred_dir / f"{pid}.pdb")
                    found[pid] = str(z)
    for cif in download_dir.rglob("*_model_0.cif"):
        pid = wanted.get(norm(cif.name))
        if pid and pid not in found:
            _cif_to_pdb(cif.read_text(), pred_dir / f"{pid}.pdb")
            found[pid] = str(cif)
    return sorted(found)


def _cif_to_pdb(text: str, out: Path):
    doc = gemmi.cif.read_string(text)
    st = gemmi.make_structure_from_block(doc.sole_block())
    st.remove_hydrogens()
    st[0][0].name = "A"
    st.write_pdb(str(out), gemmi.PdbWriteOptions(minimal=True))
