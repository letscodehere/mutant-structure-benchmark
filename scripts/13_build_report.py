"""Step 13: build report/REPORT.md (and REPORT.docx) from report/REPORT_source.md.

Placeholders in the source are filled from the result files, so the tables
and most numbers in the report cannot drift from the data:
  {{TABLE:name}}            a generated table
  {{M:method:column}}       a value from results/tables/main_results.csv
                            (suffix _pct turns a 0-1 rate into a percentage)
  {{P:metric:a:b}}          Holm-corrected p-value from pairwise_wilcoxon.csv
  {{AF3_STATUS}}, {{ZENODO}} status sentences
"""
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mutbench.config import RESULTS, ROOT  # noqa: E402

REPORT = ROOT / "report"
TABLES = RESULTS / "tables"
ZENODO_DOI = ""   # fill in after the Zenodo upload, e.g. "https://doi.org/10.5281/zenodo.1234567"


def t_funnel():
    f = pd.read_csv(RESULTS / "dataset_stats" / "filter_funnel.csv")
    rows = ["| Step | Remaining |", "|---|---:|"]
    labels = {"all chains": "All chains in the PDB", "protein chains": "Protein chains",
              "X-ray protein chains": "... from X-ray structures", "resolution <= 2.5": "... resolution <= 2.5 A",
              "length 50-400": "... length 50-400 residues", "standard amino acids only": "... standard amino acids only",
              "unique sequences": "Unique sequences (identical chains merged)",
              "sequence pairs differing at exactly one position": "**Sequence pairs differing at exactly one position**"}
    for r in f.itertuples():
        step = labels.get(r.step, r.step)
        if r.step.startswith("removed: "):
            step = "Pairs after removing: " + r.step[9:]
        if r.step == "pairs passing QC (full dataset)":
            step = "**Full dataset (all checks passed)**"
        if r.step == "random benchmark sample":
            step = "**Benchmark set (random sample)**"
        if r.step in ("single protein chain in both entries", "length <= 300", "one pair per protein (UniProt)"):
            step = "Benchmark pool: " + r.step
        rows.append(f"| {step} | {r.pairs_remaining:,} |")
    return "Table 1. Number of chains, sequences or pairs remaining after each step.\n\n" + "\n".join(rows)


def t_dataset():
    s = json.loads((RESULTS / "dataset_stats" / "summary.json").read_text())

    def row(label, key, fmt="{:,}", pct=False):
        a, b = s[f"full_{key}"], s[f"benchmark_{key}"]
        if pct:
            return f"| {label} | {100 * a:.0f}% | {100 * b:.0f}% |"
        return f"| {label} | {fmt.format(a)} | {fmt.format(b)} |"
    rows = ["| | Full dataset | Benchmark set |", "|---|---:|---:|",
            row("Pairs", "pairs"), row("Different proteins (UniProt)", "proteins_uniprot"),
            row("Median chain length (residues)", "length_median", "{:.0f}"),
            row("Median resolution, wild type (A)", "resolution_wt_median", "{:.2f}"),
            row("Median resolution, mutant (A)", "resolution_mut_median", "{:.2f}"),
            row("Mutations to alanine", "to_ala_fraction", pct=True),
            row("Mutations to a smaller residue", "to_smaller_fraction", pct=True),
            row("Mutations to a larger residue", "to_larger_fraction", pct=True),
            row("Hydrophobic to polar/charged", "hydrophobic_to_polar_fraction", pct=True),
            row("Ligand within 5 A of the site", "ligand_near_site_fraction", pct=True),
            row("Median CA RMSD wild type vs mutant (A)", "exp_ca_rmsd_median", "{:.2f}"),
            row("Pairs with CA RMSD below 1 A", "exp_ca_rmsd_below_1A_fraction", pct=True)]
    return "Table 2. Composition and structural characteristics of the dataset.\n\n" + "\n".join(rows)


def t_methods():
    return """Table 3. Methods benchmarked. All receive the wild-type structure and the mutation.

| Method | Type | What it changes | Extra input / settings |
|---|---|---|---|
| Wild type, unchanged | reference | nothing | - |
| PDBFixer 1.12 | naive substitution (baseline) | new side chain from an ideal template | none |
| FASPR | specialised: side-chain packing | mutated side chain only | Dunbrack 2010 rotamer library |
| EvoEF2 BuildMutant | specialised: energy-based mutant builder | mutated and neighbouring side chains | 10 optimisation rounds |
| MODELLER 10.9 | general: comparative modelling | whole model rebuilt from the wild-type template | 5 models, lowest DOPE score kept |
| OpenMM 8.6 minimisation | molecular mechanics | all atoms, to the nearest energy minimum | AMBER ff99SB-ILDN, OBC implicit water |
| OpenMM 8.6 molecular dynamics | molecular dynamics | all atoms, 120 ps at 300 K | AMBER ff99SB-ILDN, OBC, 4 fs steps |
| AlphaFold 3 | general: deep learning | whole structure predicted | mutant sequence + wild-type template, AlphaFold Server |
| Second experimental structure | reference | - | independent crystal structure of the same mutant (34 pairs) |"""


def t_metrics():
    return """Table 4. Evaluation metrics.

| Metric | What it measures | Good value |
|---|---|---|
| Global CA RMSD | average distance between matching CA atoms after optimal superposition of the whole chain | low (A) |
| TM-score (TM-align) | overall fold similarity, from 0 to 1, less sensitive to small local errors | close to 1 |
| Local RMSD | all heavy atoms of the residues within 8 A of the mutated side chain, after superposing only this region's backbone. For the mutated residue only backbone and CB atoms are counted, so every method is scored on the same atoms | low (A) |
| Mutated side-chain RMSD | side-chain atoms of the mutated residue (CB onwards) in the local superposition; symmetric atoms such as the two oxygens of Asp may swap | low (A) |
| chi1 correct | the first side-chain dihedral angle of the mutated residue is within 40 degrees of the experiment (the usual threshold) | high (%) |
| chi1+chi2 correct | the first two side-chain angles are both within 40 degrees | high (%) |"""


def t_main():
    return "Table 5. Accuracy of each method on the benchmark pairs.\n\n" + (TABLES / "main_results.md").read_text()


def t_vs_wt():
    d = pd.read_csv(TABLES / "vs_wildtype_reference.csv")
    rows = ["| Method | Global CA RMSD: better / worse than wild type | Local RMSD: better / worse than wild type |",
            "|---|---:|---:|"]
    for r in d.itertuples():
        rows.append(f"| {r.name} | {r.global_better} / {r.global_worse} | {r.local_better} / {r.local_worse} |")
    return ("Table 6. Number of pairs (out of {}) where a method is closer to the experimental mutant than the unchanged "
            "wild type (difference above 0.01 A); the remaining pairs are ties.\n\n".format(d.pairs.iloc[0]) + "\n".join(rows))


def t_replicate():
    return ("Table 7. The 34 pairs that have a second experimental structure of the mutant. The last row compares the two "
            "experiments with each other.\n\n" + (TABLES / "replicate_subset.md").read_text())


def t_md_rotamer():
    return ("Table 8. How each method changed the chi1 angle of the naive (PDBFixer) model, for the 72 mutated "
            "residues that have a chi1 angle. Fixed: naive chi1 wrong, method right. Broken: naive chi1 right, method "
            "wrong. McNemar p: exact test on fixed versus broken (not corrected for multiple comparisons).\n\n"
            + (TABLES / "md_rotamer_changes.md").read_text())


def t_md_flex():
    return ("Table 9. Does the residue-by-residue displacement during MD match crystallographic mobility and the real "
            "wild-type-to-mutant differences? One Spearman correlation per protein (100 proteins); Wilcoxon test of "
            "the 100 values against zero.\n\n" + (TABLES / "md_flexibility.md").read_text())


def mdf(key):
    v = json.loads((TABLES / "md_flexibility_summary.json").read_text())
    for k in key.split("."):
        v = v[int(k)] if isinstance(v, list) else v[k]
    if isinstance(v, int):
        return f"{v:,}"
    return f"{v:.1e}" if abs(v) < 0.001 else f"{v:.2f}"


def md_drift():
    logs = list((RESULTS / "predictions" / "openmm_md").glob("log*.csv"))
    if not logs:
        return "n/a"
    d = pd.concat(pd.read_csv(x) for x in logs)
    drift = d.extra.map(lambda e: json.loads(e).get("md_final_ca_drift_A"))
    return f"{drift.median():.2f}"


def fill(text):
    main = pd.read_csv(TABLES / "main_results.csv").set_index("method")
    for part in TABLES.glob("partial_*.csv"):
        extra = pd.read_csv(part).set_index("method")
        extra = extra.loc[[m for m in extra.index if m not in main.index]]
        main = pd.concat([main, extra])
    vs = pd.read_csv(TABLES / "vs_wildtype_reference.csv").set_index("method")
    pw = pd.read_csv(TABLES / "pairwise_wilcoxon.csv")
    tables = dict(funnel=t_funnel, dataset=t_dataset, methods=t_methods, metrics=t_metrics, main=t_main,
                  vs_wt=t_vs_wt, replicate=t_replicate, md_rotamer=t_md_rotamer,
                  md_flex=t_md_flex)

    def m(match):
        method, col = match.group(1), match.group(2)
        if col.endswith("_pct"):
            return f"{100 * main.loc[method, col[:-4] + '_mean']:.0f}%"
        return f"{main.loc[method, col]:.2f}"

    def p(match):
        metric, a, b = match.groups()
        r = pw[(pw.metric == metric) & (((pw.method_a == a) & (pw.method_b == b)) | ((pw.method_a == b) & (pw.method_b == a)))]
        v = float(r.p_holm.iloc[0])
        return f"{v:.3f}" if v >= 0.001 else f"{v:.1e}"

    text = re.sub(r"\{\{TABLE:(\w+)\}\}", lambda x: tables[x.group(1)](), text)
    text = re.sub(r"\{\{M:(\w+):(\w+)\}\}", m, text)
    text = re.sub(r"\{\{N:(\w+)\}\}", lambda x: str(int(main.loc[x.group(1), "pairs"])), text)
    text = re.sub(r"\{\{VS:(\w+):(\w+)\}\}", lambda x: str(int(vs.loc[x.group(1), x.group(2)])), text)
    text = text.replace("{{MDDRIFT}}", md_drift())
    rot = pd.read_csv(TABLES / "md_rotamer_changes.csv").set_index("method")
    text = re.sub(r"\{\{MDF:([\w.]+)\}\}", lambda x: mdf(x.group(1)), text)
    text = re.sub(r"\{\{ROT_P:(\w+)\}\}", lambda x: f"{rot.loc[x.group(1), 'mcnemar_p']:.3f}", text)
    text = re.sub(r"\{\{ROT:(\w+):(\w+)\}\}", lambda x: str(rot.loc[x.group(1), x.group(2)]), text)
    text = re.sub(r"\{\{P:(\w+):(\w+):(\w+)\}\}", p, text)
    af3 = RESULTS / "predictions" / "alphafold3"
    n_af3 = len(list(af3.glob("*.pdb"))) if af3.exists() else 0
    status = ("**AlphaFold 3 status.** The AlphaFold 3 jobs (one per pair) are prepared in "
              "`results/alphafold3_server_jobs/` and are being run through the AlphaFold Server; "
              f"results are available for {n_af3} of 100 pairs. The AlphaFold 3 rows in the tables are filled "
              "in automatically as results arrive (see `docs/ALPHAFOLD3.md`).") if n_af3 < 100 else ""
    text = text.replace("{{AF3_STATUS}}", status)
    text = text.replace("{{ZENODO}}", ZENODO_DOI or "*DOI to be added after upload (see `docs/ZENODO.md`).*")
    left = re.findall(r"\{\{[^}]+\}\}", text)
    if left:
        sys.exit(f"unfilled placeholders: {left}")
    return text


CSS = """
@page { size: A4; margin: 2.2cm; @bottom-center { content: counter(page); font-size: 9pt; } }
body { font-family: "DejaVu Serif", Georgia, serif; font-size: 10.5pt; line-height: 1.45; }
h1 { font-size: 13pt; margin-top: 1.2em; } h2 { font-size: 11.5pt; }
header h1.title { font-size: 16pt; text-align: center; } p.author, p.date { text-align: center; margin: 0.2em; }
table { border-collapse: collapse; font-size: 8pt; width: 100%; margin: 0.6em 0; }
th, td { border-bottom: 1px solid #bbb; padding: 2px 4px; } th { border-bottom: 1.5px solid #333; }
img { max-width: 100%; } figure { margin: 0.8em 0; } figcaption { font-size: 9pt; }
code { font-size: 9pt; }
"""

# The paper numbers its tables independently of the report.
PAPER_CAPTIONS = {"Table 5. Accuracy of each method": "Table 1. Accuracy of each method",
                  "Table 8. How each method": "Table 2. How each method",
                  "Table 9. Does the residue": "Table 3. Does the residue"}


def build(source: str, stem: str, captions=None):
    text = fill((REPORT / source).read_text())
    for a, b in (captions or {}).items():
        text = text.replace(a, b)
    (REPORT / f"{stem}.md").write_text(text)
    if not shutil.which("pandoc"):
        print(f"wrote report/{stem}.md (install pandoc for .docx/.pdf)")
        return
    subprocess.run(["pandoc", f"{stem}.md", "-o", f"{stem}.docx", "--resource-path=."], cwd=REPORT, check=True)
    try:
        from weasyprint import HTML
        (REPORT / "_style.css").write_text(CSS)
        subprocess.run(["pandoc", f"{stem}.md", "-s", "-o", f"{stem}.html", "--css=_style.css",
                        "--resource-path=.", "--metadata", "lang=en"], cwd=REPORT, check=True)
        HTML(filename=str(REPORT / f"{stem}.html"), base_url=str(REPORT)).write_pdf(str(REPORT / f"{stem}.pdf"))
        (REPORT / f"{stem}.html").unlink()
        (REPORT / "_style.css").unlink()
    except ImportError:
        pass
    print(f"wrote report/{stem}.md/.docx/.pdf")


def main():
    build("REPORT_source.md", "REPORT")
    build("PAPER_source.md", "PAPER", PAPER_CAPTIONS)


if __name__ == "__main__":
    main()
