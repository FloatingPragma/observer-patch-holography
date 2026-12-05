"""Exercise the three-bank inversion on full receiver distributions and blinded counts."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.guard_reconstruction import boundary, material as m, work


def test_source_and_receiver_against_birth_book_and_timed_propagator():
    laws, _, _ = m.source()
    nominal = m.detector([1, 2])
    filed = json.loads(m.PATHS.read_bytes())
    for kind, address in (("shared", m.material.GUARD), ("private", m.material.PRIVATE)):
        outputs = np.einsum("sq,tqjk->stjk", laws[kind], nominal)
        red_minus_green = outputs[..., 0] - outputs[..., 1]
        contrasts = (red_minus_green[..., 0] - red_minus_green[..., 1])/2
        comparison = filed["conditional_guard_profiles"][str(address)]
        np.testing.assert_allclose(contrasts, [comparison["disagree"][1:], comparison["agree"][1:]],
                                   atol=3e-14, rtol=0)
    held = m.detector(2.127)[0]
    for q in range(7):
        for j, launch in enumerate((m.material.RED, m.material.GREEN)):
            h, signs, start = m.material.generator(q, launch, (0, 1))
            probs = abs(expm(-1j*2.127*h)[:, start])**2
            expected = [probs[signs == d].sum() for d in (1, -1, 0)]
            np.testing.assert_allclose(held[q, j], expected, atol=3e-14, rtol=0)


def test_counter_totals_incompatible_records_and_loss_of_contrast():
    with pytest.raises(ValueError, match="counts"):
        m.gain([[0, 0, m.N], [0, 1, m.N]])
    assert m.invert({"shared": 0.1, "private": 0.1, "single": 0.1}, 0.01) == [0, 1]
    assert m.invert({"shared": 0.3, "private": 0.1, "single": 0.1}, 0.01) is None
    for x in (0, 0.3, 1):
        gains = dict(shared=0.07 + x * 0.015, private=0.085, single=0.07)
        lower, upper = m.invert(gains, 1e-9)
        assert lower <= x <= upper


@pytest.mark.parametrize("reader", [work.measure, boundary.measure], ids=["energy", "boundary"])
@pytest.mark.parametrize("edited", ["counts", "source_interval", "gain_half_width", "confidence_family"])
def test_downstream_readers_reject_changed_material_receipts(tmp_path, monkeypatch, reader, edited):
    recorded = json.loads(m.RECEIPT.read_bytes())
    held = next(panel for panel in recorded["panels"] if panel["name"] == "held")
    if edited == "counts":
        # Preserve both the total and the signed gain in the receiving bank.
        counts = held["counts"]["shared"][0]
        counts[0] += 1
        counts[1] += 1
        counts[2] -= 2
    elif edited == "source_interval":
        held["source_interval"][0] += 0.001
    elif edited == "gain_half_width":
        held["gain_half_width"] *= 2
    else:
        recorded["confidence_family"] = 0.95
    changed = tmp_path / "material.json"
    changed.write_text(json.dumps(recorded), encoding="utf-8")
    monkeypatch.setattr(m, "RECEIPT", changed)
    with pytest.raises(ValueError, match="differs from the native acquisition"):
        reader()


def test_complete_finite_banks_predict_an_independent_signed_write():
    result = m.measure()
    assert result == json.loads(m.RECEIPT.read_bytes())
    forecast = result["held_chart_shared_forecast"]
    lo, hi = forecast["observed_shared"]
    assert forecast["held"][0] <= lo < hi <= forecast["held"][1]
    assert hi < forecast["ordinary"][0]
    runs = {run["name"]: run for run in result["panels"]}
    assert runs["ordinary"]["source_interval"][1] < runs["held"]["source_interval"][0]
    for key in ("ordinary", "held", "held_chart", "high_agreement"):
        run = runs[key]
        x = run["generating_settings"]["agreement"]
        lower, upper = run["source_interval"]
        assert lower <= x <= upper and upper-lower < 0.01
        lo, hi = run["forecast_vacant_witness"]
        wlo, whi = run["witness_interval"]
        assert lo <= wlo < whi <= hi
        if key in ("ordinary", "held"):
            lo, hi = run["claimed_native_dial_interval"]
            assert lo <= run["generating_settings"]["booked_exposure"] <= hi
            assert hi-lo < 0.003
    assert runs["parked"]["source_interval"] == [0, 1]
    altered = runs["zero_load_penalty"]
    assert altered["source_interval"] == [0, 1]
    assert altered["claimed_native_dial_interval"][0] > altered["generating_settings"]["booked_exposure"]
    # Occupied guard colours survive even when a signed propagating contrast vanishes.
    for run in runs.values():
        lo, hi = run["full_record_source_interval"]
        assert lo <= run["generating_settings"]["agreement"] <= hi
        assert hi-lo < 0.006
