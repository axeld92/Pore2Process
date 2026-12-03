"""Plot raw nose gradients versus distance and flow resolution."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pore2process_demo.io import read_json
from .nose_strain import RECORD


def plot(record, destination):
    cases = record["cases"]
    fine = cases[-1]
    depths = np.asarray(record["depths_um"])
    exposure = list(depths).index(.8)
    ns = [row["n"] for row in cases]
    fig, (profile, grids) = plt.subplots(1, 2, figsize=(10.2, 4.35), sharey=True, layout="constrained",
                                         gridspec_kw={"width_ratios": [1.35, 1]})
    profile.axvspan(0, fine["dx_um"], color="#dceaf0", alpha=.65, label="One flow-cell width")
    for key, label, color, style in (
        ("normal_compression_s_inv", "From normal velocity", "#185977", "-o"),
        ("transverse_estimate_s_inv", "From transverse gradients", "#a54d2e", "--s"),
    ):
        profile.plot(depths, fine["profiles"]["nominal"][key], style, color=color, ms=4, lw=1.8, label=label)
        values = [row["profiles"]["nominal"][key][exposure] for row in cases]
        grids.plot(ns, values, style, color=color, ms=5, lw=1.8)
    profile.set(xlabel="Distance into the liquid (µm)", ylabel="Normal compression rate (s⁻¹)",
                title="Nose profile on the 88-cell grid", xlim=(-1, depths[-1]+1))
    grids.set(xlabel="Flow cells across the channel", title="At 0.8 µm from the gas contour", xticks=ns, xlim=(35, 93))
    for ax in (profile, grids):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#d8dfe2", lw=.6)
        ax.set_axisbelow(True)
        ax.axhline(0, color="#303e45", lw=1)
    handles, labels = profile.get_legend_handles_labels()
    fig.legend([handles[i] for i in (1, 2, 0)], [labels[i] for i in (1, 2, 0)], loc="outside lower center",
               frameon=False, ncols=3)
    fig.savefig(destination, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--record", type=Path, default=RECORD)
    args = parser.parse_args()
    plot(read_json(args.record), args.output)
