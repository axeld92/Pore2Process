"""Plot the flowing-film verification, bubble sampling regions and carrier resolution."""
import argparse
import json
from pathlib import Path
import tomllib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .film_reference import mean_flux

HERE = Path(__file__).resolve().parent
NOSE = "#a24820"
WALL_FILM = "#14696a"
INK = "#35434c"


def surface_masks(profile, protocol):
    nose_start, nose_end = protocol["nose_arclength_over_H"]
    film_start, film_end = protocol["wall_film_axial_position_over_H"]
    nose = (profile["s_H"] >= nose_start) & (profile["s_H"] <= nose_end)
    film = (profile["x_H"] >= film_start) & (profile["x_H"] <= film_end)
    return nose, film


def plot(output):
    local = HERE / "bubble_patches"
    protocol = tomllib.loads((local / "protocol.toml").read_text())
    flow = json.loads((HERE / "flowing_film/reference/summary.json").read_text())
    carrier_dir = HERE / "carrier_audit/reference"
    carriers = json.loads((carrier_dir / "audit.json").read_text())
    arc = np.genfromtxt(local / "reference/surface_n32.csv", delimiter=",", names=True)
    width = carriers["width_um"]
    with np.load(carrier_dir / "meridian_n32.npz") as profile:
        s = profile["s_H"]
        x = width * profile["x_H"]
        y = width * profile["y_H"]
        nose, film = surface_masks(profile, protocol)

    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.1), layout="constrained")
    geometry, strip, resolution, uptake = axes.flat
    geometry.fill_between(x, y, 0, color="#e1e8ec")
    geometry.plot(x, y, color=INK, lw=1.3)
    geometry.plot(x[nose], y[nose], color=NOSE, lw=3.8, label="Nose")
    geometry.plot(x[film], y[film], color=WALL_FILM, lw=3.8, label="Wall film")
    geometry.axhline(-width/2, color=INK, lw=2)
    geometry.text(95, -80, "Gas", ha="center", color=INK)
    geometry.text(335, -145, "Liquid", ha="center", color=INK)
    geometry.set(xlim=(0, 385), ylim=(-211, 10), aspect="equal", xticks=[0, 100, 200, 300],
                 yticks=[-200, -100, 0], xlabel="Axial position from bubble centre (µm)",
                 ylabel="Transverse position (µm)", title="Sampling regions in the forward half of the bubble")
    geometry.legend(frameon=False, loc="lower center", bbox_to_anchor=(.49, .018), ncols=2)

    strip.axhline(0, color=INK, lw=1, alpha=.55)
    for tag, style, color in (("coarse", "o-", "#596b8b"), ("fine", "s-", WALL_FILM)):
        case = next(c for c in flow["cases"] if c["id"] == tag)
        position, errors = [], []
        for section in case["local_flux"]:
            start, stop = section["x_m"]
            reference = mean_flux(flow["diffusivity_m2_s"], case["velocity_m_s"], case["thickness_m"],
                                  case["length_m"], start, stop)
            position.append(1e6 * .5 * (start + stop))
            errors.append(100 * (section["flux_m_s"] / reference["full_advection_diffusion_m_s"] - 1))
        strip.plot(position, errors, style, color=color, label=f"{case['dx_m'] * 1e6:g} µm")
    strip.set(xlabel="Distance along the flowing film (µm)", ylabel="Flux error (%)",
              title="OpenLB flux against the analytical flowing film")
    strip.legend(frameon=False, title="Oxygen grid")

    profiles = sorted(carriers["profiles"], key=lambda row: row["n"])
    grids = [row["n"] for row in profiles]
    gaps = [row["mid_body_vertical_gap_um"] for row in profiles]
    resolution.plot(grids, gaps, "o-", color=INK)
    for row in profiles:
        count = row["mid_body_liquid_centres"]
        resolution.annotate(f"{count} {'cell' if count == 1 else 'cells'}", (row["n"], row["mid_body_vertical_gap_um"]),
                            xytext=(0, 7), textcoords="offset points", ha="center", fontsize=9)
    resolution.set(xticks=grids, xlabel="Flow cells across the channel", ylabel="Wall-to-interface gap (µm)",
                   title="Mid-body liquid film on each OpenLB flow grid")
    resolution.margins(x=.10, y=.25)

    s_flux = arc["s_over_H"]
    j = 1e3 * arc["mean_flux_m_s"]
    uptake.plot(s_flux, j, color=INK, lw=1.4, label="Normal flow from continuity")
    uptake.plot(s_flux, 1e3 * arc["alternate_mean_flux_m_s"], color="#687c98", lw=1.3,
                linestyle="--", label="Normal flow from carrier increments")
    for mask, color in ((nose, NOSE), (film, WALL_FILM)):
        selected = (s_flux >= s[mask].min()) & (s_flux <= s[mask].max())
        uptake.plot(s_flux[selected], j[selected], color=color, lw=3)
    uptake.set(xlabel="Distance along the surface from the tip, $s/H$",
               ylabel="Normalized oxygen flux (mm/s)", title="Local oxygen uptake on the 32-cell flow grid")
    uptake.legend(frameon=False, loc="upper left", fontsize=8.5)
    for axis in (strip, resolution, uptake):
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", color="#dce3e6", lw=.7)
        axis.set_axisbelow(True)
    fig.savefig(output, dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    plot(parser.parse_args().output)
