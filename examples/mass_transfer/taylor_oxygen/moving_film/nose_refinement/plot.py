"""Compare the two nose fluxes with local grid spacing and interface-width controls."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from pore2process_demo.io import read_json
from .study import REFERENCE


def plot(record, output):
    cases = {row["name"]: row for row in record["cases"]}
    parents = sorted({row["parent_n"] for row in cases.values()})
    fig, axes = plt.subplots(1, len(parents), sharey=True, squeeze=False, layout="constrained",
                             figsize=(max(9., 5*len(parents)), 4.45))
    methods = {"continuity": ("#146680", "From liquid continuity"),
               "normal": ("#B85426", "From measured normal velocity")}
    for ax, parent in zip(axes.flat, parents, strict=True):
        nominal = sorted([row for key, row in cases.items() if key == f'n{parent}_r{row["ratio"]}'],
                         key=lambda row: row["ratio"])
        fixed = [row for row in nominal if row["ratio"] == 1] + [
            row for row in cases.values() if row["name"] == f'n{parent}_r{row["ratio"]}_w{4*row["ratio"]}']
        fixed.sort(key=lambda row: row["ratio"])
        h = np.array([row["dx_um"] for row in nominal])
        curves = []
        for key, (colour, label) in methods.items():
            v = [row["oxygen"]["baseline"]["methods"][key]["nose_flux_mm_s"] for row in nominal]
            ax.plot(h, v, "-o", color=colour, label=label, lw=2, ms=5, zorder=3)
            curves.append(v)
            fixed_v = [row["oxygen"]["fixed_parent_taper"]["methods"][key]["nose_flux_mm_s"] for row in fixed]
            ax.plot([row["dx_um"] for row in fixed], fixed_v, "--s", color=colour, linewidth=1.5,
                    ms=4, markerfacecolor="white", zorder=2)
        ax.fill_between(h, *curves, color="#BCCAD0", alpha=.19, lw=0)
        ax.set_xscale("log")
        ax.set_xlim(max(h)*1.12, min(h)/1.12)
        ax.set_xticks(h, [f"{val:.3g}" for val in h])
        ax.minorticks_off()
        ax.set_title(f'{cases[f"parent{parent}"]["dx_um"]:.3g} µm background flow grid')
        ax.set_xlabel("Local flow-cell width (µm)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#DAE0E1", lw=.7)
        ax.set_axisbelow(True)
    axes.flat[0].set_ylabel("Normalized nose oxygen flux (mm/s)")
    handles = [Line2D([], [], color=color, lw=2, label=label) for color, label in methods.values()]
    handles += [Line2D([], [], color="#455458", marker="o", label="Widths follow cell size"),
                Line2D([], [], color="#455458", ls="--", marker="s", markerfacecolor="white",
                       label="Interface and correction widths fixed")]
    fig.legend(handles=handles, loc="outside lower center", ncols=2, frameon=False)
    fig.savefig(output, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--record", type=Path, default=REFERENCE/"summary.json")
    args = parser.parse_args()
    plot(read_json(args.record), args.output)
