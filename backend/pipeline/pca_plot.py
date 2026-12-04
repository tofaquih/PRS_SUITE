#!/usr/bin/env python3
"""PCA plot (Round 63): the reference people on PC1/PC2 and PC3/PC4, coloured by
population, and the person as a black diamond, to show where the person sits.

Usage: pca_plot.py PCA_PLOT_TSV OUT_PNG TITLE
  PCA_PLOT_TSV  who IID population PC1..PCn (written by score_percentiles.py)
"""
import csv
import sys

import matplotlib

matplotlib.use("Agg")   # no screen in the container: draw straight to the file
import matplotlib.pyplot as plt  # noqa: E402

PANELS = (("PC1", "PC2"), ("PC3", "PC4"))


def main(tsv, png, title):
    rows = list(csv.DictReader(open(tsv), delimiter="\t"))
    need = {"who", "population", "PC1", "PC2", "PC3", "PC4"}
    if not rows or not need <= set(rows[0]):
        sys.exit(f"{tsv}: needs the columns {', '.join(sorted(need))}")
    ref = [r for r in rows if r["who"] == "reference"]
    person = [r for r in rows if r["who"] == "person"]
    if len(person) != 1:
        sys.exit(f"{tsv}: needs exactly one row with who = person (found {len(person)})")
    person = person[0]
    pops = sorted({r["population"] or "unlabelled" for r in ref})
    colours = dict(zip(pops, plt.get_cmap("tab10" if len(pops) <= 10 else "tab20").colors))

    fig, axes = plt.subplots(1, len(PANELS), figsize=(13, 5.5))
    for ax, (x, y) in zip(axes, PANELS):
        for pop in pops:
            pts = [r for r in ref if (r["population"] or "unlabelled") == pop]
            ax.scatter([float(r[x]) for r in pts], [float(r[y]) for r in pts], s=8, alpha=0.6,
                       color=colours[pop], label=f"{pop} ({len(pts)})", linewidths=0)
        px, py = float(person[x]), float(person[y])
        ax.scatter([px], [py], s=120, marker="D", color="black", edgecolors="white", linewidths=1.2,
                   zorder=5, label="person")
        ax.annotate("person", (px, py), textcoords="offset points", xytext=(0, 10), ha="center",
                    fontweight="bold")
        ax.set_xlabel(x)
        ax.set_ylabel(y)
        ax.set_title(f"{x} vs {y}")
        ax.grid(alpha=0.3)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="center right", title="population", markerscale=1.5)
    fig.suptitle(f"{title}\nreference panel (coloured by population) and the person (black)")
    fig.tight_layout(rect=(0, 0, 0.88, 1))
    fig.savefig(png, dpi=120)
    print(f"  PCA plot written: {png.rsplit('/', 1)[-1]}", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
