"""Step 10: describe the dataset (size, composition, structural characteristics).

Outputs (results/dataset_stats/):
  filter_funnel.csv          how many pairs survive each filtering step
  summary.json               headline numbers used in the report
  substitutions_full.csv     20x20 count matrix wild-type -> mutant residue
  benchmark_site_features.csv secondary structure and burial of each mutated site
  figures in report/figures/ (fig1_..., fig2_...)
"""
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from Bio.PDB import PDBParser  # noqa: E402
from Bio.PDB.SASA import ShrakeRupley  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import FIGURES, INTERIM, PROCESSED, RESULTS  # noqa: E402

OUT = RESULTS / "dataset_stats"
AA = list("AGVLIMFWPSTCYNQDEKRH")   # grouped: small/hydrophobic, polar, charged
# Maximum accessible surface areas (Tien et al. 2013, theoretical) for relative SASA
MAX_ASA = dict(A=129, R=274, N=195, D=193, C=167, Q=225, E=223, G=104, H=224, I=197, L=201, K=236,
               M=224, F=240, P=159, S=155, T=172, W=285, Y=263, V=174)
HYDROPHOBIC = set("AVLIMFWC")
# side-chain volume (A^3, Zamyatnin 1972) to classify size change
VOLUME = dict(G=60.1, A=88.6, S=89.0, C=108.5, D=111.1, P=112.7, N=114.1, T=116.1, E=138.4, V=140.0,
              Q=143.8, H=153.2, M=162.9, I=166.7, L=166.7, K=168.6, R=173.4, F=189.9, Y=193.6, W=227.8)


def funnel():
    s1 = pd.read_csv(INTERIM / "stage1_filter_counts.csv", index_col=0)["count"]
    qc = pd.read_csv(INTERIM / "qc_pairs.csv")
    sel = pd.read_csv(INTERIM / "benchmark_selection_counts.csv", index_col=0)["pairs"]
    rows = [("Stage 1 (sequence)", k, int(v)) for k, v in s1.items()]
    n = len(qc)
    order = ["fail: mutation not annotated in either entry", "fail: both entries are variants at this site",
             "fail: annotation does not match an engineered mutation", "fail: R-free above 0.30",
             "fail: fewer than 90% of residues modelled", "fail: mutation site not modelled",
             "fail: residue in coordinates does not match sequence", "fail: site or its neighbours incomplete"]
    counts = qc.status.value_counts()
    for reason in order + [r for r in counts.index if r not in order and r != "pass"]:
        if reason in counts:
            n -= counts[reason]
            rows.append(("Stage 2 (structure QC)", reason.replace("fail: ", "removed: "), int(n)))
    rows += [("Stage 3 (benchmark subset)", k, int(v)) for k, v in sel.items()]
    df = pd.DataFrame(rows, columns=["stage", "step", "pairs_remaining"])
    df.to_csv(OUT / "filter_funnel.csv", index=False)
    return df


def site_features(bench):
    """Secondary structure (DSSP via pydssp) and relative SASA of the mutated residue in the wild type."""
    import pydssp
    parser = PDBParser(QUIET=True)
    rows = []
    for r in bench.itertuples():
        path = PROCESSED / "pairs" / r.pair_id / "wt.pdb"
        st = parser.get_structure("wt", path)
        ShrakeRupley().compute(st[0], level="R")
        res = st[0]["A"][int(r.position)]
        rsa = min(1.0, res.sasa / MAX_ASA[r.wt_aa])
        # pydssp needs N, CA, C, O for every residue
        coords, nums = [], []
        for x in st[0]["A"]:
            if all(a in x for a in ("N", "CA", "C", "O")):
                coords.append([x[a].coord for a in ("N", "CA", "C", "O")])
                nums.append(x.id[1])
        ss = pydssp.assign(np.array(coords), out_type="c3")
        ss_site = ss[nums.index(int(r.position))]
        rows.append(dict(pair_id=r.pair_id, rsa=rsa, burial="buried" if rsa < 0.2 else "exposed",
                         sec_struct={"H": "helix", "E": "strand", "-": "coil"}[ss_site]))
    return pd.DataFrame(rows)


def describe(df, label):
    vol = df.mut_aa.map(VOLUME) - df.wt_aa.map(VOLUME)
    return {
        f"{label}_pairs": int(len(df)),
        f"{label}_proteins_uniprot": int(df.protein_group.nunique()),
        f"{label}_unique_wt_entries": int(df.wt_pdb.nunique()),
        f"{label}_unique_mut_entries": int(df.mut_pdb.nunique()),
        f"{label}_length_median": float(df.length.median()),
        f"{label}_resolution_wt_median": float(df.wt_resolution.median()),
        f"{label}_resolution_mut_median": float(df.mut_resolution.median()),
        f"{label}_to_ala_fraction": float((df.mut_aa == "A").mean()),
        f"{label}_to_smaller_fraction": float((vol < -10).mean()),
        f"{label}_to_larger_fraction": float((vol > 10).mean()),
        f"{label}_hydrophobic_to_polar_fraction": float((df.wt_aa.isin(HYDROPHOBIC) & ~df.mut_aa.isin(HYDROPHOBIC)).mean()),
        f"{label}_ligand_near_site_fraction": float(df.ligand_near_site.mean()),
        f"{label}_exp_ca_rmsd_median": float(df.exp_ca_rmsd.median()),
        f"{label}_exp_ca_rmsd_q1": float(df.exp_ca_rmsd.quantile(0.25)),
        f"{label}_exp_ca_rmsd_q3": float(df.exp_ca_rmsd.quantile(0.75)),
        f"{label}_exp_ca_rmsd_below_1A_fraction": float((df.exp_ca_rmsd < 1).mean()),
        f"{label}_exp_site_ca_shift_median": float(df.exp_site_ca_shift.median()),
        f"{label}_single_chain_fraction": float(((df.wt_protein_chains == 1) & (df.mut_protein_chains == 1)).mean()),
    }


def figures(full, bench):
    FIGURES.mkdir(parents=True, exist_ok=True)
    # Fig 1: overview of the full dataset
    fig, ax = plt.subplots(2, 2, figsize=(10, 7.5))
    ax[0, 0].hist(full.length, bins=35, color="#4C72B0")
    ax[0, 0].set(xlabel="Chain length (residues)", ylabel="Pairs", title="a) Protein length")
    ax[0, 1].hist(np.maximum(full.wt_resolution, full.mut_resolution), bins=30, color="#4C72B0")
    ax[0, 1].set(xlabel="Worse resolution of the two structures (A)", ylabel="Pairs", title="b) Resolution")
    ax[1, 0].hist(np.clip(full.exp_ca_rmsd, 0, 3), bins=40, color="#DD8452")
    ax[1, 0].set(xlabel="CA RMSD wild type vs mutant (A, clipped at 3)", ylabel="Pairs",
                 title="c) How much does one mutation change the structure?")
    year = pd.to_datetime(full.mut_release, errors="coerce").dt.year
    ax[1, 1].hist(year.dropna(), bins=range(1975, 2027), color="#55A868")
    ax[1, 1].set(xlabel="Release year of the mutant structure", ylabel="Pairs", title="d) Release year")
    fig.tight_layout()
    fig.savefig(FIGURES / "fig1_dataset_overview.png", dpi=200)
    plt.close(fig)

    # Fig 2: substitution matrix (full dataset)
    mat = pd.crosstab(full.wt_aa, full.mut_aa).reindex(index=AA, columns=AA, fill_value=0)
    mat.to_csv(OUT / "substitutions_full.csv")
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    im = ax.imshow(np.log10(mat.values + 1), cmap="viridis")
    ax.set_xticks(range(20), AA)
    ax.set_yticks(range(20), AA)
    ax.set(xlabel="Mutant residue", ylabel="Wild-type residue",
           title=f"Substitutions in the full dataset (n = {len(full):,})")
    cb = fig.colorbar(im, ax=ax)
    cb.set_label("log10(count + 1)")
    fig.tight_layout()
    fig.savefig(FIGURES / "fig2_substitution_matrix.png", dpi=200)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    full = pd.read_csv(PROCESSED / "dataset_all_pairs.csv")
    bench = pd.read_csv(PROCESSED / "benchmark_pairs.csv")
    f = funnel()
    print(f.to_string(index=False))
    summary = {**describe(full, "full"), **describe(bench, "benchmark")}
    top_proteins = full.groupby("protein_group").size().sort_values(ascending=False).head(5)
    summary["full_top5_proteins"] = {k: int(v) for k, v in top_proteins.items()}
    summary["full_top5_proteins_titles"] = {k: full[full.protein_group == k].title.iloc[0] for k in top_proteins.index}
    summary["full_most_common_mutant_residues"] = full.mut_aa.value_counts().head(5).to_dict()
    sf = site_features(bench)
    sf.to_csv(OUT / "benchmark_site_features.csv", index=False)
    summary["benchmark_buried_fraction"] = float((sf.burial == "buried").mean())
    summary["benchmark_sec_struct"] = sf.sec_struct.value_counts().to_dict()
    reps = pd.read_csv(PROCESSED / "mutant_replicates.csv")
    summary["benchmark_pairs_with_replicate"] = int(len(reps))
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    figures(full, bench)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
