"""Central settings for the whole pipeline.

Every filtering threshold used to build the dataset lives here, so the
numbers quoted in the report can be checked against one file.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = DATA / "raw"
INTERIM = DATA / "interim"
PROCESSED = DATA / "processed"
RESULTS = ROOT / "results"
FIGURES = ROOT / "report" / "figures"

# Frozen PDB snapshot (RCSB "PDB archive snapshots" on AWS Open Data).
# Using a dated snapshot makes the dataset exactly reproducible.
PDB_SNAPSHOT = "20260101"
SNAPSHOT_URL = f"https://pdbsnapshots.s3.us-west-2.amazonaws.com/{PDB_SNAPSHOT}/pub/pdb"

# ---- Stage 1: sequence-level filters -------------------------------------
METHOD = "X-RAY DIFFRACTION"
MAX_RESOLUTION = 2.5          # Angstrom, both structures of a pair
MIN_LEN, MAX_LEN = 50, 400     # SEQRES length of the chain
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

# ---- Stage 2: structure-level quality control -----------------------------
MIN_OBSERVED_FRACTION = 0.90   # fraction of SEQRES residues with coordinates
SITE_WINDOW = 5                # residues on each side of the mutation that must be modelled
MAX_RFREE = 0.30               # crystallographic R-free, when reported

# ---- Stage 3: redundancy control -----------------------------------------
MAX_PAIRS_PER_PROTEIN = 5      # at most N mutations per wild-type protein (UniProt / sequence cluster)
TARGET_PAIRS = 150             # size of the final benchmark set

# ---- Evaluation -----------------------------------------------------------
LOCAL_RADIUS = 8.0             # Angstrom around the mutated residue for "local RMSD"
CHI_TOLERANCE = 40.0           # degrees: a side-chain chi angle is "correct" within this
RANDOM_SEED = 2027
