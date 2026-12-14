#!/usr/bin/env bash
# Reproduce the whole study. See README.md for installing the tools first.
set -euo pipefail
cd "$(dirname "$0")"

python scripts/01_download_pdb_index.py      # PDB index files (frozen 2026-01-01 snapshot)
python scripts/02_find_candidate_pairs.py    # chain pairs that differ at exactly one residue
python scripts/03_download_structures.py     # mmCIF files of every candidate (~2.5 GB)
python scripts/04_quality_control.py         # wild type vs mutant + structure QC
python scripts/05_select_benchmark.py        # full dataset table + 100-pair benchmark subset
python scripts/06_prepare_structures.py      # clean input / reference files

python scripts/07_run_methods.py --method wt_copy
python scripts/07_run_methods.py --method pdbfixer --workers 4
python scripts/07_run_methods.py --method faspr    --workers 4
python scripts/07_run_methods.py --method evoef2   --workers 4
python scripts/07_run_methods.py --method modeller --workers 4     # needs MODELLER + licence key
python scripts/07_run_methods.py --method openmm_min                # slow on CPU (or GitHub Actions)
python scripts/07_run_methods.py --method openmm_md                 # very slow on CPU (or GitHub Actions)
python scripts/08_alphafold3_server.py prepare                      # then upload to alphafoldserver.com
python scripts/08_alphafold3_server.py import                       # after downloading the results

python scripts/09_evaluate.py
python scripts/10_dataset_statistics.py
python scripts/11_analysis.py
python scripts/14_md_analysis.py       # what MD adds: rotamer changes, flexibility
python scripts/15_workflow_figure.py
python scripts/13_build_report.py
python scripts/12_make_zenodo_package.py
