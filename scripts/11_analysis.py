"""Step 11: compare the methods statistically and make the result figures/tables.

Reads  results/metrics_per_pair.csv
Writes results/tables/*.csv and *.md, report/figures/fig3..fig6

Statistics used (all standard and simple):
  * median and mean per method, with 95% bootstrap confidence intervals for the
    mean (2,000 resamples of the pairs);
  * Friedman test: do the methods differ at all on the same pairs?
  * Wilcoxon signed-rank test for every pair of methods on the same pairs,
    with Holm correction for multiple comparisons;
  * for chi accuracy (yes/no per pair) the mean is the success rate, and the
    confidence interval comes from the same bootstrap.
The main comparison uses the methods that produced a model for every pair, so
all methods are judged on exactly the same proteins. A method with missing
pairs is compared separately on the pairs it covers (partial_<method> tables).
"""
import json
import sys
from itertools import combinations
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import FIGURES, PROCESSED, RANDOM_SEED, RESULTS  # noqa: E402

TABLES = RESULTS / "tables"
NAMES = {
    "wt_copy": "Wild type, unchanged (reference)",
    "pdbfixer": "Naive substitution (PDBFixer)",
    "faspr": "FASPR (side-chain packing)",
    "evoef2": "EvoEF2 (BuildMutant)",
    "modeller": "MODELLER (comparative modelling)",
    "openmm_min": "OpenMM energy minimisation",
    "openmm_md": "OpenMM molecular dynamics",
    "alphafold3": "AlphaFold 3 (AlphaFold Server)",
    "experimental_replicate": "Second experimental structure (reference)",
}
ORDER = ["wt_copy", "pdbfixer", "faspr", "evoef2", "modeller", "openmm_min", "openmm_md", "alphafold3"]
METRICS = [  # (column, label, higher_is_better)
    ("global_ca_rmsd", "Global CA RMSD (A)", False),
    ("tm_score", "TM-score", True),
    ("local_rmsd", "Local all-atom RMSD, 8 A pocket (A)", False),
    ("site_sc_rmsd", "Mutated side-chain RMSD (A)", False),
    ("chi1_ok", "chi1 correct (within 40 deg)", True),
    ("chi12_ok", "chi1 and chi2 correct", True),
    ("pocket_chi1_acc", "Neighbour chi1 accuracy", True),
]
COLORS = {"wt_copy": "#999999", "pdbfixer": "#8172B3", "faspr": "#4C72B0", "evoef2": "#55A868",
          "modeller": "#C44E52", "openmm_min": "#DD8452", "openmm_md": "#937860", "alphafold3": "#DA8BC3",
          "experimental_replicate": "#333333"}
rng = np.random.default_rng(RANDOM_SEED)


def boot_ci(x, n=2000):
    x = np.asarray(x, dtype=float)
    x = x[~np.isnan(x)]
    if len(x) == 0:
        return np.nan, np.nan
    means = rng.choice(x, size=(n, len(x)), replace=True).mean(1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def summary_table(df, methods, pairs):
    rows = []
    for m in methods:
        d = df[(df.method == m) & df.pair_id.isin(pairs)]
        row = {"method": m, "name": NAMES[m], "pairs": len(d)}
        for col, _, _ in METRICS:
            if col not in d:
                continue
            v = d[col].astype(float).dropna()
            lo, hi = boot_ci(v)
            row[f"{col}_n"] = len(v)
            row[f"{col}_mean"] = v.mean() if len(v) else np.nan
            row[f"{col}_median"] = v.median() if len(v) else np.nan
            row[f"{col}_ci_low"], row[f"{col}_ci_high"] = lo, hi
        rows.append(row)
    return pd.DataFrame(rows)


def paired_tests(df, methods, pairs, col):
    wide = df[df.pair_id.isin(pairs) & df.method.isin(methods)].pivot(index="pair_id", columns="method", values=col)
    wide = wide[[m for m in methods if m in wide]].dropna()
    out = {"metric": col, "pairs_used": int(len(wide)), "methods": list(wide.columns)}
    if len(wide) < 5 or wide.shape[1] < 3:
        return out, pd.DataFrame()
    fr = stats.friedmanchisquare(*[wide[c] for c in wide.columns])
    out["friedman_chi2"], out["friedman_p"] = float(fr.statistic), float(fr.pvalue)
    rows = []
    for a, b in combinations(wide.columns, 2):
        diff = wide[a] - wide[b]
        if (diff == 0).all():
            p = 1.0
        else:
            p = stats.wilcoxon(wide[a], wide[b], zero_method="wilcox").pvalue
        rows.append(dict(metric=col, method_a=a, method_b=b, median_a=wide[a].median(), median_b=wide[b].median(),
                         mean_diff_a_minus_b=diff.mean(), a_better_pairs=int((diff < 0).sum()),
                         b_better_pairs=int((diff > 0).sum()), ties=int((diff == 0).sum()), p_raw=p))
    t = pd.DataFrame(rows)
    t["p_holm"] = multipletests(t.p_raw, method="holm")[1]
    return out, t


def fmt(x, d=2):
    return "-" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.{d}f}"


def markdown_main(tab):
    lines = ["| Method | Pairs | Global CA RMSD (A) | TM-score | Local RMSD (A) | Mutated side-chain RMSD (A) "
             "| chi1 correct | chi1+chi2 correct |",
             "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for r in tab.itertuples():
        def mm(col, d=2, pct=False):
            mean = getattr(r, f"{col}_mean", np.nan)
            med = getattr(r, f"{col}_median", np.nan)
            if pct:
                lo, hi = getattr(r, f"{col}_ci_low", np.nan), getattr(r, f"{col}_ci_high", np.nan)
                n = getattr(r, f"{col}_n", 0)
                return "-" if not n else f"{100 * mean:.0f}% [{100 * lo:.0f}-{100 * hi:.0f}] (n={n})"
            return "-" if np.isnan(mean) else f"{fmt(med, d)} / {fmt(mean, d)}"
        lines.append(f"| {r.name} | {r.pairs} | {mm('global_ca_rmsd')} | {mm('tm_score', 3)} | {mm('local_rmsd')} "
                     f"| {mm('site_sc_rmsd')} | {mm('chi1_ok', pct=True)} | {mm('chi12_ok', pct=True)} |")
    return "\n".join(lines) + "\n\nValues are median / mean; chi columns give success rate [95% bootstrap CI].\n"


def figures(df, methods, pairs, feats):
    d = df[df.method.isin(methods) & df.pair_id.isin(pairs)]
    labels = [NAMES[m].split(" (")[0] for m in methods]
    # Fig 3: distributions of the three RMSD metrics
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    for ax, (col, title) in zip(axes, [("global_ca_rmsd", "a) Global CA RMSD"), ("local_rmsd", "b) Local RMSD (8 A pocket)"),
                                       ("site_sc_rmsd", "c) Mutated side chain RMSD")]):
        data = [d[d.method == m][col].dropna().values for m in methods]
        keep = [i for i, x in enumerate(data) if len(x)]
        bp = ax.boxplot([data[i] for i in keep], vert=False, showfliers=False, patch_artist=True)
        for patch, i in zip(bp["boxes"], keep):
            patch.set_facecolor(COLORS[methods[i]])
            patch.set_alpha(0.7)
        for j, i in enumerate(keep):
            y = rng.normal(j + 1, 0.06, len(data[i]))
            ax.scatter(data[i], y, s=6, color="k", alpha=0.35)
        ax.set_yticks(range(1, len(keep) + 1), [labels[i] for i in keep])
        ax.set_xlabel("Angstrom (lower is better)")
        ax.set_title(title)
        ax.invert_yaxis()
    fig.tight_layout()
    fig.savefig(FIGURES / "fig3_rmsd_by_method.png", dpi=200)
    plt.close(fig)

    # Fig 4: chi accuracy with CIs
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ms = [m for m in methods if m != "wt_copy"]
    for k, col in enumerate(["chi1_ok", "chi12_ok"]):
        vals = [d[d.method == m][col].dropna() for m in ms]
        means = [v.mean() if len(v) else np.nan for v in vals]
        cis = [boot_ci(v) for v in vals]
        x = np.arange(len(ms)) + (k - 0.5) * 0.38
        ax.bar(x, means, 0.38, yerr=[[mn - c[0] for mn, c in zip(means, cis)], [c[1] - mn for mn, c in zip(means, cis)]],
               capsize=3, label=["chi1 within 40 deg", "chi1 and chi2 within 40 deg"][k],
               color=["#4C72B0", "#DD8452"][k])
    ax.set_xticks(range(len(ms)), [NAMES[m].split(" (")[0] for m in ms], rotation=25, ha="right")
    ax.set_ylabel("Fraction of mutated residues correct")
    ax.set_ylim(0, 1)
    ax.legend()
    ax.set_title("Side-chain conformation of the mutated residue")
    fig.tight_layout()
    fig.savefig(FIGURES / "fig4_chi_accuracy.png", dpi=200)
    plt.close(fig)

    # Fig 5: buried vs exposed
    dd = d.merge(feats[["pair_id", "burial"]], on="pair_id")
    fig, ax = plt.subplots(figsize=(8, 4.8))
    for k, b in enumerate(["buried", "exposed"]):
        means = [dd[(dd.method == m) & (dd.burial == b)].site_sc_rmsd.mean() for m in ms]
        ax.bar(np.arange(len(ms)) + (k - 0.5) * 0.38, means, 0.38, label=f"{b} site", color=["#55A868", "#C44E52"][k])
    ax.set_xticks(range(len(ms)), [NAMES[m].split(" (")[0] for m in ms], rotation=25, ha="right")
    ax.set_ylabel("Mean mutated side-chain RMSD (A)")
    ax.legend()
    ax.set_title("Buried sites (relative SASA < 20%) vs exposed sites")
    fig.tight_layout()
    fig.savefig(FIGURES / "fig5_buried_vs_exposed.png", dpi=200)
    plt.close(fig)


def main():
    TABLES.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(RESULTS / "metrics_per_pair.csv")
    df = df[df.scored == True]  # noqa: E712
    bench = pd.read_csv(PROCESSED / "benchmark_pairs.csv")
    feats = pd.read_csv(RESULTS / "dataset_stats" / "benchmark_site_features.csv")
    # methods with a prediction for every pair form the main comparison; methods
    # that are still running (or failed on some pairs) are compared on their own pairs
    for old in TABLES.glob("partial_*"):
        old.unlink()
    cover = df.groupby("method").pair_id.nunique()
    methods = [m for m in ORDER if cover.get(m, 0) == len(bench)]
    partial = [m for m in ORDER if 0 < cover.get(m, 0) < len(bench)]
    pairs = set(bench.pair_id)
    for m in methods:
        pairs &= set(df[df.method == m].pair_id)
    pairs = sorted(pairs)
    info = {"methods_compared": methods, "methods_partial": partial, "common_pairs": len(pairs),
            "coverage": {m: int(cover.get(m, 0)) for m in ORDER}}

    main_tab = summary_table(df, methods, pairs)
    main_tab.to_csv(TABLES / "main_results.csv", index=False)
    (TABLES / "main_results.md").write_text(markdown_main(main_tab))

    # statistical tests: local metrics over all real methods; site metrics exclude wt_copy (different residue)
    all_tests, tests_info = [], {}
    for col in ["global_ca_rmsd", "local_rmsd", "site_sc_rmsd", "chi1_err"]:
        ms = [m for m in methods if not (m == "wt_copy" and col in ("site_sc_rmsd", "chi1_err"))]
        o, t = paired_tests(df, ms, pairs, col)
        tests_info[col] = o
        all_tests.append(t)
    pd.concat(all_tests).to_csv(TABLES / "pairwise_wilcoxon.csv", index=False)
    info["friedman"] = tests_info

    # how often does each method beat simply returning the wild type?
    beat = []
    w = df[df.pair_id.isin(pairs)].pivot(index="pair_id", columns="method", values="local_rmsd")
    g = df[df.pair_id.isin(pairs)].pivot(index="pair_id", columns="method", values="global_ca_rmsd")
    for m in methods:
        if m == "wt_copy":
            continue
        beat.append(dict(method=m, name=NAMES[m],
                         global_better=int((g[m] < g.wt_copy - 0.01).sum()), global_worse=int((g[m] > g.wt_copy + 0.01).sum()),
                         local_better=int((w[m] < w.wt_copy - 0.01).sum()), local_worse=int((w[m] > w.wt_copy + 0.01).sum()),
                         pairs=len(pairs)))
    pd.DataFrame(beat).to_csv(TABLES / "vs_wildtype_reference.csv", index=False)

    # experimental replicate: on the pairs that have one
    rep_pairs = sorted(set(df[df.method == "experimental_replicate"].pair_id) & set(pairs))
    rep_tab = summary_table(df, methods + ["experimental_replicate"], rep_pairs)
    rep_tab.to_csv(TABLES / "replicate_subset.csv", index=False)
    (TABLES / "replicate_subset.md").write_text(markdown_main(rep_tab))
    info["replicate_pairs"] = len(rep_pairs)

    # stratified by burial and by size change of the substitution
    dd = df[df.pair_id.isin(pairs) & df.method.isin(methods)].merge(feats, on="pair_id").merge(
        bench[["pair_id", "wt_aa", "mut_aa"]], on="pair_id")
    strat = dd.groupby(["method", "burial"]).agg(pairs=("pair_id", "nunique"), site_sc_rmsd_mean=("site_sc_rmsd", "mean"),
                                                 chi1_ok_mean=("chi1_ok", "mean"), local_rmsd_mean=("local_rmsd", "mean"))
    strat.to_csv(TABLES / "by_burial.csv")
    ss = dd.groupby(["method", "sec_struct"]).agg(pairs=("pair_id", "nunique"), local_rmsd_mean=("local_rmsd", "mean"),
                                                  site_sc_rmsd_mean=("site_sc_rmsd", "mean"))
    ss.to_csv(TABLES / "by_secondary_structure.csv")

    # partial methods (e.g. AlphaFold 3 before all jobs are back): compare on their own pairs
    for m in partial:
        pp = sorted(set(df[df.method == m].pair_id) & set(pairs))
        t = summary_table(df, methods + [m], pp)
        t.to_csv(TABLES / f"partial_{m}.csv", index=False)
        (TABLES / f"partial_{m}.md").write_text(markdown_main(t))
        info[f"partial_{m}_pairs"] = len(pp)

    # AlphaFold 3 training cut-off (30 Sep 2021): results on mutants released after it
    if "alphafold3" in methods + partial:
        new = bench[pd.to_datetime(bench.mut_release) > "2021-09-30"].pair_id
        pp = sorted(set(new) & set(df[df.method == "alphafold3"].pair_id) & set(pairs))
        t = summary_table(df, methods + [m for m in partial if m == "alphafold3"], pp)
        t.to_csv(TABLES / "after_af3_training_cutoff.csv", index=False)
        (TABLES / "after_af3_training_cutoff.md").write_text(markdown_main(t))
        info["after_af3_cutoff_pairs"] = len(pp)

    (TABLES / "analysis_info.json").write_text(json.dumps(info, indent=2, default=float))
    figures(df, methods + partial, pairs, feats)
    print(json.dumps(info, indent=2, default=float))
    print((TABLES / "main_results.md").read_text())


if __name__ == "__main__":
    main()
