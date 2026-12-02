"""Plot native wall resolution, tracked interface motion and paired oxygen fluxes."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pore2process_demo.io import read_json
from .assessment import REFERENCE, assessment
from .wall import AGE_RANGE, sections, velocity_diagnostics


def plot(output):
    pairs = assessment()["comparisons"]
    ns = [p["n"] for p in pairs]
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6), layout="constrained")
    phase, motion, difference, uptake = axes.flat
    colors = plt.get_cmap("viridis")([.15, .46, .72])
    phase.axhline(.5, color="#63717a", ls="--", lw=.8)
    phase.axhline(.9, color="#63717a", ls=":", lw=.8)
    for n, color in zip(ns, colors):
        with np.load(REFERENCE/f"kinematic_input_n{n}.npz") as native:
            y, phi, ux = sections(native)
            t = native["t_star"]
            gap = velocity_diagnostics(y, phi, ux)["gap_um"][:, 0]
            mid = np.argmin(np.abs(t-2.))
            phase.plot(y*1e6, phi[mid, 0], "o-", color=color, ms=4, lw=1.5, label=str(n))
            knots = np.r_[AGE_RANGE[0], t[(t>AGE_RANGE[0]) & (t<AGE_RANGE[1])], AGE_RANGE[1]]
            gap_at_t = np.interp(knots,t,gap)
            scale_us = float(native["H_m"]/native["U0_m_s"])*1e6
            motion.plot((knots-knots[0])*scale_us, gap_at_t-gap_at_t[0], "-o", color=color,
                        lw=1.5, ms=3, label=str(n))
    phase.set(xlim=(0, 38), ylim=(-.035, 1.045), xlabel="Distance from the no-slip wall (µm)",
              ylabel="Liquid phase fraction", title="Native flow cells in the mid-body film")
    phase.legend(frameon=False, loc="upper right", fontsize=8.5,
                 title="Flow cells across channel", title_fontsize=8.5)
    motion.set(xlabel="Time since oxygen exposure began (µs)", ylabel="Change in mid-body gap (µm)",
               title="Interface motion relative to the bubble centre")
    motion.axhline(0, color="#63717a", lw=.7)
    motion.legend(frameon=False, fontsize=8.5, title="Flow cells across channel", title_fontsize=8.5)

    kin = [read_json(REFERENCE/f"kinematics_n{n}.json") for n in ns]
    for region,label,color in (("nose","Nose","#a34b29"), ("wall_film","Wall film","#116d72")):
        for measure,method,style in (("liquid_minus_interface","liquid cells","-o"),
                                     ("diffuse_minus_interface","both phases","--s")):
            rms = [1000*record["regions"][region][measure]["rms_m_s"] for record in kin]
            difference.plot(ns, rms, style, ms=4, lw=1.7, color=color, label=f"{label}, {method}")
    difference.set(xlabel="Flow cells across the channel", ylabel="RMS normal speed mismatch (mm/s)",
                   title="Liquid speed minus measured interface speed", xticks=ns)
    difference.legend(frameon=False, fontsize=8.2)

    for closure, label, color in (("continuity", "Continuity", "#28567c"),
                                  ("normal", "Normal velocity", "#a14e68")):
        for kind, style in (("moving", "-o"), ("frozen", "--s")):
            value = [row[kind][closure]["film_excess_percent"] for row in pairs]
            uptake.plot(ns, value, style, ms=4, color=color, lw=1.7, label=f"{label}, {kind}")
    uptake.axhline(0, lw=.8, color="#63717a")
    uptake.set(xlabel="Flow cells across the channel", ylabel="Film–nose flux difference (% of nose)",
               title="Regional oxygen uptake on matched flow fields", xticks=ns)
    uptake.legend(frameon=False, fontsize=8.2)
    for ax in axes.flat:
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y", color="#dfe4e8", lw=.6)
        ax.set_axisbelow(True)
    fig.savefig(output,dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    plot(parser.parse_args().output)
