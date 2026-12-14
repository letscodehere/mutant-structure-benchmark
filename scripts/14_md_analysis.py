"""Step 14: what the molecular dynamics (MD) runs add beyond the accuracy table.

Three questions, answered from files the pipeline already writes:

1. Rotamer changes. MD starts from the naive PDBFixer model. For each mutated
   residue with a chi1 angle, did MD keep, fix or break the naive chi1? The same
   is counted for energy minimisation, which starts from the same model.
   Paired difference: exact McNemar test on the discordant pairs.

2. Flexibility. For every residue, the MD displacement is the CA distance
   between the final MD model and its starting structure (the wild-type
   coordinates) after a global CA superposition. Is this displacement larger
   where the crystal shows high mobility (B-factor of the wild-type entry) and
   where the backbone really differs between the wild-type and mutant crystals?
   Per-pair Spearman correlations, and a pooled ROC AUC for finding residues
   whose CA moves > 1 A between the two crystals. The crystallographic
   B-factor of the wild type is the natural baseline for the AUC.

3. Distance from the mutation. Does MD move residues near the mutation (CA
   within 8 A of the site CA) more than distant residues of the same protein?

Writes results/tables/md_*.csv/.md and report/figures/fig6_md_flexibility.png
"""
import json
import sys
from pathlib import Path

import gemmi
import matplotlib
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import PROCESSED, RESULTS  # noqa: E402
from mutbench.structure import kabsch  # noqa: E402

PAIRS = PROCESSED / "pairs"
PRED = RESULTS / "predictions"
TABLES = RESULTS / "tables"
FIGS = Path(__file__).resolve().parents[1] / "report" / "figures"
MOVE_CUTOFF = 1.0
NEAR_SITE = 8.0


def ca_and_b(path):
    st = gemmi.read_structure(str(path))
    out = {}
    for res in st[0][0]:
        a = res.find_atom("CA", "*")
        if a is not None:
            out.setdefault(res.seqid.num, (np.array(a.pos.tolist()), a.b_iso))
    return out


def superposed_dist(P, Q):
    R, t = kabsch(P, Q)
    return np.linalg.norm(P @ R.T + t - Q, axis=1)


def rotamer_changes(metrics):
    rows = []
    piv = metrics.pivot_table(index="pair_id", columns="method", values="chi1_ok", aggfunc="first")
    for m in ("openmm_min", "openmm_md", "faspr", "evoef2", "alphafold3", "modeller"):
        d = piv[["pdbfixer", m]].dropna().astype(bool)
        fixed = int((~d.pdbfixer & d[m]).sum())
        broken = int((d.pdbfixer & ~d[m]).sum())
        n_disc = fixed + broken
        p = stats.binomtest(fixed, n_disc, 0.5).pvalue if n_disc else 1.0
        rows.append(dict(method=m, residues=len(d), naive_wrong=int((~d.pdbfixer).sum()),
                         fixed=fixed, broken=broken, kept_right=int((d.pdbfixer & d[m]).sum()),
                         still_wrong=int((~d.pdbfixer & ~d[m]).sum()), mcnemar_p=p))
    return pd.DataFrame(rows)


def flexibility(bench):
    per_pair, pooled = [], []
    for r in bench.itertuples():
        md_p = PRED / "openmm_md" / f"{r.pair_id}.pdb"
        if not md_p.exists():
            continue
        wt, mut, md = ca_and_b(PAIRS / r.pair_id / "wt.pdb"), ca_and_b(PAIRS / r.pair_id / "mut_exp.pdb"), ca_and_b(md_p)
        common = sorted(set(wt) & set(mut) & set(md))
        if len(common) < 30 or int(r.position) not in common:
            continue
        W = np.array([wt[i][0] for i in common])
        M = np.array([mut[i][0] for i in common])
        D = np.array([md[i][0] for i in common])
        b = np.array([wt[i][1] for i in common])
        md_move = superposed_dist(D, W)
        exp_move = superposed_dist(M, W)
        site = W[common.index(int(r.position))]
        near = np.linalg.norm(W - site, axis=1) <= NEAR_SITE
        rho_b = stats.spearmanr(md_move, b).statistic
        rho_e = stats.spearmanr(md_move, exp_move).statistic
        rho_be = stats.spearmanr(b, exp_move).statistic
        per_pair.append(dict(pair_id=r.pair_id, residues=len(common), rho_md_bfactor=rho_b,
                             rho_md_expmove=rho_e, rho_bfactor_expmove=rho_be,
                             md_move_median=float(np.median(md_move)),
                             md_move_near_site=float(np.median(md_move[near])),
                             md_move_far=float(np.median(md_move[~near])),
                             exp_moved_residues=int((exp_move > MOVE_CUTOFF).sum())))
        # per-protein ranks so that proteins with large overall drift do not dominate the pooled AUC
        pooled.append(pd.DataFrame(dict(pair_id=r.pair_id, md_rank=stats.rankdata(md_move) / len(md_move),
                                        b_rank=stats.rankdata(b) / len(b), moved=exp_move > MOVE_CUTOFF,
                                        near=near)))
    return pd.DataFrame(per_pair), pd.concat(pooled, ignore_index=True)


def auc(score, label):
    label = np.asarray(label, bool)
    if label.all() or (~label).all():
        return np.nan
    r = stats.rankdata(score)
    n1, n0 = label.sum(), (~label).sum()
    return (r[label].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def boot_auc(df, col, n=2000, seed=2027):
    rng = np.random.default_rng(seed)
    groups = [g for _, g in df.groupby("pair_id")]
    vals = []
    for _ in range(n):
        s = pd.concat([groups[i] for i in rng.integers(0, len(groups), len(groups))])
        vals.append(auc(s[col], s.moved))
    return np.nanpercentile(vals, [2.5, 97.5])


def to_md(df, floatfmt="{:.2f}"):
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, row in df.iterrows():
        cells = [floatfmt.format(v) if isinstance(v, float) else str(v) for v in row]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def main():
    bench = pd.read_csv(PROCESSED / "benchmark_pairs.csv")
    metrics = pd.read_csv(RESULTS / "metrics_per_pair.csv")
    TABLES.mkdir(parents=True, exist_ok=True)

    rot = rotamer_changes(metrics)
    rot["changed"] = rot.fixed + rot.broken
    rot.to_csv(TABLES / "md_rotamer_changes.csv", index=False)

    pp, pooled = flexibility(bench)
    pp.to_csv(TABLES / "md_flexibility_per_pair.csv", index=False)

    summary = {"pairs": len(pp)}
    for c in ("rho_md_bfactor", "rho_md_expmove", "rho_bfactor_expmove"):
        v = pp[c].dropna()
        summary[c] = dict(median=float(v.median()), positive_pairs=int((v > 0).sum()), n=int(len(v)),
                          wilcoxon_p=float(stats.wilcoxon(v).pvalue))
    summary["residues"] = int(len(pooled))
    summary["moved_residues"] = int(pooled.moved.sum())
    summary["pairs_with_moved_residues"] = int((pp.exp_moved_residues > 0).sum())
    for col in ("md_rank", "b_rank"):
        lo, hi = boot_auc(pooled, col)
        summary[f"auc_{col}"] = dict(value=float(auc(pooled[col], pooled.moved)), ci=[float(lo), float(hi)])
    pooled["combined"] = (pooled.md_rank + pooled.b_rank) / 2
    lo, hi = boot_auc(pooled, "combined")
    summary["auc_combined"] = dict(value=float(auc(pooled.combined, pooled.moved)), ci=[float(lo), float(hi)])
    near_far = pp.md_move_near_site - pp.md_move_far
    summary["near_vs_far"] = dict(median_near=float(pp.md_move_near_site.median()),
                                  median_far=float(pp.md_move_far.median()),
                                  pairs_near_larger=int((near_far > 0).sum()),
                                  wilcoxon_p=float(stats.wilcoxon(near_far).pvalue))
    (TABLES / "md_flexibility_summary.json").write_text(json.dumps(summary, indent=2))

    names = {"openmm_min": "OpenMM energy minimisation", "openmm_md": "OpenMM molecular dynamics",
             "faspr": "FASPR", "evoef2": "EvoEF2", "alphafold3": "AlphaFold 3", "modeller": "MODELLER"}
    t = rot.drop(columns="changed")
    t["method"] = t.method.map(names)
    t["mcnemar_p"] = t.mcnemar_p.map(lambda p: f"{p:.2g}")
    t = t.rename(columns={"method": "Method", "residues": "Residues", "naive_wrong": "Naive chi1 wrong",
                          "fixed": "Fixed", "broken": "Broken", "kept_right": "Kept right",
                          "still_wrong": "Still wrong", "mcnemar_p": "McNemar p"})
    (TABLES / "md_rotamer_changes.md").write_text(to_md(t))

    a = summary
    flex = pd.DataFrame([
        ["MD displacement vs wild-type B-factor (Spearman, per protein)",
         f"{a['rho_md_bfactor']['median']:.2f}", f"{a['rho_md_bfactor']['positive_pairs']}/{a['rho_md_bfactor']['n']}",
         f"{a['rho_md_bfactor']['wilcoxon_p']:.1g}"],
        ["MD displacement vs wild-type-to-mutant CA shift (Spearman, per protein)",
         f"{a['rho_md_expmove']['median']:.2f}", f"{a['rho_md_expmove']['positive_pairs']}/{a['rho_md_expmove']['n']}",
         f"{a['rho_md_expmove']['wilcoxon_p']:.1g}"],
        ["Wild-type B-factor vs wild-type-to-mutant CA shift (Spearman, per protein)",
         f"{a['rho_bfactor_expmove']['median']:.2f}",
         f"{a['rho_bfactor_expmove']['positive_pairs']}/{a['rho_bfactor_expmove']['n']}",
         f"{a['rho_bfactor_expmove']['wilcoxon_p']:.1g}"],
    ], columns=["Comparison", "Median rho", "Proteins with rho > 0", "Wilcoxon p"])
    (TABLES / "md_flexibility.md").write_text(to_md(flex))

    # figure: per-protein correlations + ROC curves
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    data = [pp.rho_md_bfactor.dropna(), pp.rho_md_expmove.dropna(), pp.rho_bfactor_expmove.dropna()]
    ax[0].boxplot(data, widths=0.5, showfliers=False)
    for i, v in enumerate(data, 1):
        ax[0].scatter(np.random.default_rng(i).normal(i, 0.06, len(v)), v, s=8, alpha=0.5, color="tab:blue")
    ax[0].axhline(0, color="grey", lw=0.8)
    ax[0].set_xticks([1, 2, 3], ["MD move vs\nB-factor", "MD move vs\nexp. shift", "B-factor vs\nexp. shift"])
    ax[0].set_ylabel("Spearman rho (one point per protein)")
    ax[0].set_title("A. Per-protein correlations")
    for col, lab, colr in (("md_rank", "MD displacement", "tab:blue"), ("b_rank", "Wild-type B-factor", "tab:orange"),
                           ("combined", "Both (mean rank)", "tab:green")):
        order = np.argsort(-pooled[col].values)
        y = pooled.moved.values[order]
        tpr = np.concatenate([[0], np.cumsum(y) / y.sum()])
        fpr = np.concatenate([[0], np.cumsum(~y) / (~y).sum()])
        ax[1].plot(fpr, tpr, color=colr, label=f"{lab} (AUC {summary['auc_' + col]['value']:.2f})")
    ax[1].plot([0, 1], [0, 1], color="grey", lw=0.8, ls="--")
    ax[1].set_xlabel("False positive rate")
    ax[1].set_ylabel("True positive rate")
    ax[1].set_title(f"B. Finding residues that move > {MOVE_CUTOFF:.0f} Å")
    ax[1].legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIGS / "fig6_md_flexibility.png", dpi=200)
    print(json.dumps(summary, indent=2))
    print(rot.to_string())


if __name__ == "__main__":
    main()
