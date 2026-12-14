"""Step 2: find chain pairs whose SEQRES sequences differ at exactly one position.

Idea (simple to explain):
  * Keep protein chains from X-ray entries with resolution <= 2.5 A and
    length 50-400 that only contain the 20 standard amino acids.
  * Collapse identical sequences (the same protein is often deposited many times).
  * Two sequences of the same length that differ at exactly one position must
    share either their first half or their second half exactly. So we bucket
    sequences by (length, first half) and (length, second half) and only
    compare sequences inside a bucket. This makes an all-vs-all search over
    the whole PDB take about a minute.

Output: data/interim/candidate_pairs.csv (one row per pair of *sequences*,
with the best-resolution entry chosen to represent each sequence).
"""
import gzip
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import (INTERIM, MAX_LEN, MAX_RESOLUTION, METHOD, MIN_LEN,  # noqa: E402
                             RAW, STANDARD_AA)


def read_entries():
    """entries.idx -> {pdb_id: resolution} for X-ray entries."""
    res = {}
    with open(RAW / "entries.idx", encoding="latin-1") as fh:
        for line in fh.readlines()[2:]:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8 or f[7].strip() != METHOD:
                continue
            try:
                r = float(f[6].split(",")[0])
            except ValueError:
                continue
            res[f[0].lower()] = r
    return res


def read_seqres(resolution):
    """Yield (pdb_id, chain, sequence, title) for chains passing stage-1 filters."""
    stats = defaultdict(int)
    with gzip.open(RAW / "pdb_seqres.txt.gz", "rt") as fh:
        header = None
        for line in fh:
            if line.startswith(">"):
                header = line[1:].strip()
                continue
            seq = line.strip()
            parts = header.split()
            pdb_id, chain = parts[0].split("_", 1)
            stats["all chains"] += 1
            if parts[1] != "mol:protein":
                continue
            stats["protein chains"] += 1
            r = resolution.get(pdb_id)
            if r is None:
                continue
            stats["X-ray protein chains"] += 1
            if r > MAX_RESOLUTION:
                continue
            stats[f"resolution <= {MAX_RESOLUTION}"] += 1
            if not (MIN_LEN <= len(seq) <= MAX_LEN):
                continue
            stats[f"length {MIN_LEN}-{MAX_LEN}"] += 1
            if set(seq) - STANDARD_AA:
                continue
            stats["standard amino acids only"] += 1
            yield pdb_id, chain, seq, " ".join(parts[3:]), r, stats


def main():
    resolution = read_entries()
    by_seq = defaultdict(list)   # sequence -> [(resolution, pdb, chain, title)]
    stats = None
    for pdb_id, chain, seq, title, r, stats in read_seqres(resolution):
        by_seq[seq].append((r, pdb_id, chain, title))
    stats = dict(stats)
    stats["unique sequences"] = len(by_seq)

    # Bucket by halves; any Hamming-1 pair shares one half exactly.
    buckets = defaultdict(list)
    for seq in by_seq:
        h = len(seq) // 2
        buckets[(len(seq), 0, seq[:h])].append(seq)
        buckets[(len(seq), 1, seq[h:])].append(seq)

    pairs = set()
    for members in buckets.values():
        if len(members) < 2:
            continue
        for a, b in combinations(members, 2):
            diff = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
            if len(diff) == 1:
                pairs.add((a, b, diff[0]) if a < b else (b, a, diff[0]))

    rows = []
    for a, b, pos in pairs:
        ea, eb = min(by_seq[a]), min(by_seq[b])   # best resolution entry for each sequence
        rows.append(dict(
            seqA=a, seqB=b, seqres_pos=pos + 1, aaA=a[pos], aaB=b[pos], length=len(a),
            pdbA=ea[1], chainA=ea[2], resA=ea[0], n_entries_A=len({e[1] for e in by_seq[a]}),
            pdbB=eb[1], chainB=eb[2], resB=eb[0], n_entries_B=len({e[1] for e in by_seq[b]}),
            title=ea[3],
            # other entries with exactly the same sequences (used later as experimental replicates)
            entriesA=";".join(sorted({f"{e[1]}_{e[2]}" for e in by_seq[a]})),
            entriesB=";".join(sorted({f"{e[1]}_{e[2]}" for e in by_seq[b]})),
        ))
    df = pd.DataFrame(rows).sort_values(["length", "pdbA"]).reset_index(drop=True)
    stats["sequence pairs differing at exactly one position"] = len(df)
    INTERIM.mkdir(parents=True, exist_ok=True)
    df.to_csv(INTERIM / "candidate_pairs.csv", index=False)
    pd.Series(stats).to_csv(INTERIM / "stage1_filter_counts.csv", header=["count"])
    for k, v in stats.items():
        print(f"{k:55s} {v:>9,}")


if __name__ == "__main__":
    main()
