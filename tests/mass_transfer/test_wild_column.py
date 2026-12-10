import copy
import json
import math

import pytest
from examples.mass_transfer.wild_column import check, run


def snapshot():
    return json.loads((run.HERE/"reference/summary.json").read_text())


def test_column_area_and_gas_rate_are_on_the_correct_volume_bases():
    for c in run.conditions():
        d,eps=c["diameter_m"],c["gas_fraction"]
        volume_liquid=60e-6
        volume_gas=volume_liquid*eps/(1-eps)
        count=volume_gas/(math.pi*d**3/6)
        assert count*math.pi*d*d/volume_liquid==pytest.approx(c["area_per_liquid_volume_m_inv"])
        assert c["assumed_slip_m_s"]*eps==pytest.approx(.01*c["gas_velocity_cm_s"])
    assert [r["diameter_m"]*1000 for r in run.conditions()]==pytest.approx([.932,1.668],abs=.001)


def test_benchmark_is_held_out_and_sensitivity_changes_area_and_speed(monkeypatch):
    cases=run.plan()
    assert cases["low_holdup_plus"]["case"]["assumed_slip_m_s"]<cases["low_fine"]["case"]["assumed_slip_m_s"]
    assert cases["low_holdup_plus"]["case"]["area_per_liquid_volume_m_inv"]>cases["low_fine"]["case"]["area_per_liquid_volume_m_inv"]
    orig=run.read
    def without_benchmark(path):
        value=orig(path)
        if path==run.EVIDENCE:
            del value["fig8"]
        return value
    monkeypatch.setattr(run,"read",without_benchmark)
    assert run.plan()==cases


def test_column_numerics_and_comparison():
    s=snapshot()
    audit=check.audit(s)
    assert audit["prediction_errors_percent"]==pytest.approx([14.36,-38.77],abs=.1)
    assert s["measured_low_plotted_bar_per_s"][0]<s["rows"][0]["predicted_kLa_per_s"]<s["measured_low_plotted_bar_per_s"][1]
    assert s["measured_high_plotted_bar_per_s"] is None


def test_histogram_preserves_published_area_and_exposes_digitization_limit():
    s=snapshot()
    a=s["rows"][1]["area_per_liquid_volume_m_inv"]
    r=s["high_histogram_sensitivity"][1]
    assert r["histogram_d32_mm"]==pytest.approx(1.397,abs=.003)
    assert r["histogram_d32_mm"]<s["rows"][1]["diameter_m"]*1000
    assert r["kLa_with_published_d32_area_per_s"]==pytest.approx(a*r["area_weighted_kL_m_s"])
    assert r["kLa_with_histogram_area_per_s"]>r["kLa_with_published_d32_area_per_s"]


def test_native_count_corruption_is_detected():
    s=copy.deepcopy(snapshot())
    s["openlb"]["low_fine"]["primary"]["escaped_counts"][0]+=25
    with pytest.raises(ValueError,match="particle counts"):
        check.audit(s)
