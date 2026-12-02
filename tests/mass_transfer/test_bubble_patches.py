"""Cross-check published surface profiles and shared oxygen flux bookkeeping."""
import json

import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.bubble_patches.check import validate_budget
from examples.mass_transfer.taylor_oxygen.bubble_patches.study import CARRIERS, HERE, P


def test_both_plotted_reconstructions_reproduce_the_reported_region_means():
    cases = json.loads((HERE / "reference/patches.json").read_text())["cases"]
    data = np.genfromtxt(HERE / "reference/surface_n32.csv", delimiter=",", names=True)
    with np.load(CARRIERS / "meridian_n32.npz") as profile:
        film_arcs = np.interp(P["wall_film_axial_position_over_H"], profile["x_H"][::-1], profile["s_H"][::-1])
        edges = np.linspace(0, profile["s_H"][-1], len(data) + 1)
    np.testing.assert_allclose(data["s_over_H"], (edges[:-1] + edges[1:]) / 2, atol=1e-12)
    intervals = {"nose": P["nose_arclength_over_H"], "wall_film": sorted(film_arcs)}
    for column, case in (("mean_flux_m_s", "bubble_n32_0.1"), ("alternate_mean_flux_m_s", "measured_normal")):
        for region, (lo, hi) in intervals.items():
            arclength = np.maximum(0, np.minimum(edges[1:], hi) - np.maximum(edges[:-1], lo))
            observed = np.average(data[column], weights=arclength)
            assert observed == pytest.approx(cases[case]["regions"][region]["mean_flux_m_s"], rel=1e-12)


def test_unchanged_total_cannot_hide_misallocated_fine_and_bulk_oxygen():
    case = json.loads((HERE / "reference/patches.json").read_text())["cases"]["bubble_n40_0.1"]
    delta = .01 * case["gas_supply_m2"]
    case["bulk_gain_m2"] += delta
    case["fine_gain_m2"] -= delta
    with pytest.raises(ValueError, match="independent layer inventories"):
        validate_budget(case)
