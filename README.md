# Mutant structure benchmark

Can computational methods predict how a protein's 3D structure changes when one
amino acid is mutated? This repository:

1. **builds a dataset** of wild-type / single-point-mutant protein structure pairs
   from the Protein Data Bank (PDB): two X-ray structures of the same protein whose
   sequences differ at exactly one position;
2. **benchmarks prediction methods**: each method gets the wild-type structure and
   the mutation, predicts the mutant structure, and the prediction is compared with
   the experimentally determined mutant structure.

The written report is [`report/REPORT.md`](report/REPORT.md) (also `.docx` and `.pdf`), and a
shorter single-column paper version is [`report/PAPER.md`](report/PAPER.md) (`.docx`, `.pdf`).

| | |
|---|---|
| Full dataset | 6,725 wild-type / mutant pairs, 2,194 different proteins |
| Benchmark set | 100 pairs, 100 different proteins (one pair per protein) |
| Methods | PDBFixer (naive substitution), FASPR, EvoEF2, MODELLER, OpenMM energy minimisation, OpenMM molecular dynamics, AlphaFold 3 |
| Metrics | global CA RMSD, TM-score, local RMSD around the mutation, side-chain RMSD and chi-angle accuracy of the mutated residue |
| Data source | frozen PDB snapshot of 1 January 2026 (RCSB PDB archive on AWS) |

### Main findings

* A single mutation rarely changes the overall structure (median CA RMSD 0.36 Å), so global scores cannot separate methods; local and side-chain metrics can.
* AlphaFold 3 (with the wild type as template) placed the mutated side chain best (chi1 correct 88%), followed by EvoEF2 (82%); the difference was not significant after correction and disappeared on post-training-cutoff mutants.
* Fixed-backbone tools never lost accuracy away from the mutation; methods that rebuild or simulate the whole protein did.
* Molecular dynamics was the least accurate predictor of crystal coordinates, but its residue displacement tracked crystallographic B-factors (positive in 98 of 100 proteins) and found residues that really differ between wild-type and mutant crystals (ROC AUC 0.70, as good as B-factors). See report Section 4.5.

## Repository layout

```
mutbench/            Python package
  config.py          every threshold used in the study (one place)
  structure.py       reading structures, chi angles, superposition
  metrics.py         accuracy metrics
  methods/           one wrapper per prediction method
scripts/             numbered pipeline steps 01-15 (run in order, or ./run_all.sh)
data/interim/        candidate pairs, QC decision for every pair, filter counts
data/processed/      dataset_all_pairs.csv (full dataset), benchmark_pairs.csv,
                     pairs/<pair_id>/ clean input + reference structures
results/predictions/ predicted mutant structure of every method for every pair
results/metrics_per_pair.csv   every score for every method and pair
results/tables/      summary tables and statistical tests
results/dataset_stats/ dataset statistics
report/              report and figures
docs/                AlphaFold 3 and Zenodo instructions
tests/               sanity tests for the metrics
.github/workflows/   GitHub Actions job that runs the OpenMM simulations
```

A pair is named `<wt_pdb>_<chain>__<mutant_pdb>_<chain>__<mutation>`, e.g.
`1ris_A__1lou_A__L30A`: wild type 1RIS chain A, mutant 1LOU chain A, Leu30 -> Ala
(position = index in the SEQRES sequence).

## Pipeline

| Step | Script | What it does |
|---|---|---|
| 1 | `01_download_pdb_index.py` | Download the PDB sequence file and entry index (2026-01-01 snapshot) |
| 2 | `02_find_candidate_pairs.py` | X-ray, resolution <= 2.5 A, length 50-400, standard residues; find all chain pairs whose sequences differ at exactly one position |
| 3 | `03_download_structures.py` | Download the mmCIF file of every candidate entry |
| 4 | `04_quality_control.py` | Decide which structure is the wild type (from the depositors' "engineered mutation" annotation) and check structure quality |
| 5 | `05_select_benchmark.py` | Write the full dataset; select 100 non-redundant pairs for benchmarking |
| 6 | `06_prepare_structures.py` | Write clean single-chain files, numbered by sequence position |
| 7 | `07_run_methods.py` | Run the methods |
| 8 | `08_alphafold3_server.py` | Make AlphaFold Server job files / import the results |
| 9 | `09_evaluate.py` | Score every prediction |
| 10 | `10_dataset_statistics.py` | Dataset statistics and figures |
| 11 | `11_analysis.py` | Method comparison, statistical tests, figures |
| 12 | `12_make_zenodo_package.py` | Bundle data and results for Zenodo |
| 13 | `13_build_report.py` | Fill the report and paper templates with the results; write .md, .docx and .pdf |
| 14 | `14_md_analysis.py` | Extra MD analysis: rotamer changes, MD flexibility vs B-factors and real wild-type-to-mutant shifts |
| 15 | `15_workflow_figure.py` | Workflow overview figure |

## Installation

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
pip install "git+https://github.com/openmm/pdbfixer.git@v1.12"

# FASPR and EvoEF2 (open source, C++)
git clone https://github.com/tommyhuangthu/FASPR.git  tools/FASPR  && (cd tools/FASPR  && g++ -O3 --fast-math -o FASPR src/*.cpp)
git clone https://github.com/tommyhuangthu/EvoEF2.git tools/EvoEF2 && (cd tools/EvoEF2 && g++ -O3 --fast-math -o EvoEF2 src/*.cpp)
export MUTBENCH_TOOLS=$PWD/tools

# MODELLER (free academic licence key: https://salilab.org/modeller/registration.html)
KEY_MODELLER=<your key> conda create -p ./modenv -c salilab -c conda-forge python=3.11 modeller
export MODELLER_PYTHON=$PWD/modenv/bin/python
```

Then `./run_all.sh`, or run the scripts one by one. Steps 1-6 take about 10
minutes plus the 2.5 GB download. The fast methods take minutes. OpenMM MD takes
about 25 minutes per pair on 4 CPU cores, so it was run on GitHub Actions
(`.github/workflows/run_md.yml`, 20 parallel jobs). AlphaFold 3 is run through the
AlphaFold Server: see [`docs/ALPHAFOLD3.md`](docs/ALPHAFOLD3.md).

Tests: `python -m pytest tests`

## Software versions used

Python 3.13, OpenMM 8.6.1, PDBFixer 1.12, gemmi 0.7.5, TM-align (tmtools 0.3.0),
MODELLER 10.9, FASPR (commit 0d55732), EvoEF2 (commit 38df01d), AlphaFold 3 (AlphaFold Server).

## Data availability

The dataset and all results are packaged for Zenodo by step 12; see
[`docs/ZENODO.md`](docs/ZENODO.md). Zenodo DOI: *to be added after upload*.

## Licence

Code: MIT. Data derived from the PDB, which is freely available (CC0).
