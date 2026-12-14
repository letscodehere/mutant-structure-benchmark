"""Step 15: draw the workflow overview figure (report/figures/fig0_workflow.png)."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "report" / "figures" / "fig0_workflow.png"

BOXES = [
    ("PDB snapshot\n1 Jan 2026\n1,073,785 chains", "#dbe9f6"),
    ("Filter X-ray chains\n(<= 2.5 A, 50-400 aa)\n71,170 unique sequences", "#dbe9f6"),
    ("Find sequence pairs\ndiffering at one position\n14,833 pairs", "#dbe9f6"),
    ("Assign wild type from\nengineered-mutation\nannotation + QC\n6,725 pairs", "#dbe9f6"),
    ("Benchmark subset\n1 pair per protein\nsingle chain, <= 300 aa\n100 pairs", "#fde9d0"),
]
METHODS = ("Same input for every method:\nwild-type structure + mutation\n\nNaive substitution (PDBFixer)\nSide-chain packing (FASPR)\nEnergy-based builder (EvoEF2)\n"
           "Comparative modelling (MODELLER)\nMinimisation + MD (OpenMM)\nDeep learning (AlphaFold 3)")
EVAL = ("Score against experimental mutant:\nglobal CA RMSD, TM-score,\nlocal RMSD, side-chain RMSD, chi1/chi2\n"
        "+ unchanged wild type and second\ncrystal structure as references\n+ MD flexibility analysis")


def box(ax, x, y, w, h, text, color, fs=8):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02", fc=color, ec="#444", lw=0.8))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs)


def arrow(ax, a, b):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=12, color="#444", lw=1))


def main():
    fig, ax = plt.subplots(figsize=(11, 4.2))
    ax.set_xlim(0, 11)
    ax.set_ylim(0, 4.2)
    ax.axis("off")
    w, h, y = 1.95, 1.3, 2.6
    for i, (t, c) in enumerate(BOXES):
        x = 0.1 + i * 2.2
        box(ax, x, y, w, h, t, c)
        if i:
            arrow(ax, (x - 0.25, y + h / 2), (x, y + h / 2))
    box(ax, 4.6, 0.1, 2.9, 2.1, METHODS, "#e3f1df")
    box(ax, 7.9, 0.1, 3.0, 2.1, EVAL, "#efe3f4")
    arrow(ax, (9.9, 2.6), (6.9, 2.25))
    arrow(ax, (7.5, 1.1), (7.9, 1.1))
    ax.text(0.1, 1.9, "Part 1: dataset", fontsize=10, weight="bold", color="#2a5d8f")
    ax.text(0.1, 1.5, "Part 2: benchmark", fontsize=10, weight="bold", color="#b26b00")
    fig.tight_layout()
    fig.savefig(OUT, dpi=200)


if __name__ == "__main__":
    main()
