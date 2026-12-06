#!/usr/bin/env python3
"""The example figure of the README: four curves with their kplexity fits.

Reads the example curves bundled with the web explorer (docs/data/dtol_reference.json) and fits each with the model of
this package. Run from the repository root:  python3 assets/make_examples.py
Writes assets/kplexity_examples.png and .svg.
"""
import io
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from kplex.model import curve_from_fit, fit_kplexity

ROOT = Path(__file__).resolve().parents[1]
PANELS = [("ecoli", "Escherichia coli", "bacterium"), ("arabidopsis", "Arabidopsis thaliana", "plant"),
          ("coccinella", "Coccinella septempunctata", "invertebrate"), ("human", "Homo sapiens", "vertebrate")]


def main():
    ex = json.loads((ROOT / "docs/data/dtol_reference.json").read_text())["examples"]
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "svg.fonttype": "none",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.2), sharex=True, sharey=True)
    for a, (key, species, group) in zip(axes.flat, PANELS):
        d = pd.read_csv(io.StringIO(ex[key]["csv"]))
        k, y = d.k.to_numpy(float), (d.unique_kmers / d.total_kmers).to_numpy(float)
        f = fit_kplexity(k, y, genome_bp=float(d.total_kmers.iloc[0] + d.k.iloc[0] - 1))
        a.plot(k, y, "o", ms=2.2, color="#B8C0CC", zorder=1)
        a.plot(k, curve_from_fit(k, f), color="#D9534F", lw=1.6, zorder=2, label="kplexity fit")
        a.axhline(f["A"], color="#555555", lw=0.6, ls=":", zorder=0)
        a.set_title(species, loc="left", fontsize=10, fontstyle="italic", fontweight="bold")
        a.text(0.97, 0.06, f"{group}\nplateau A = {f['A']:.3f}\nnear copies S = {f['S']:.3f}\n"
               f"divergence = {100 * f['divergence']:.1f}%", transform=a.transAxes, ha="right", va="bottom",
               fontsize=8, color="#333333", linespacing=1.4)
        a.set(xlim=(5, 151), ylim=(0, 1.02), xticks=[5, 50, 100, 150], yticks=[0, 0.5, 1])
        a.grid(axis="y", color="#EEEEEE", lw=0.8)
    for a in axes[1]:
        a.set_xlabel("k-mer length, k")
    for a in axes[:, 0]:
        a.set_ylabel("fraction of distinct k-mers")
    axes[0, 0].legend(loc="center right", frameon=False, fontsize=8)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(ROOT / f"assets/kplexity_examples.{ext}", dpi=300)
    print("assets/kplexity_examples.png, .svg")


if __name__ == "__main__":
    main()
