"""Compare with independent analytic delivery and finite-difference probes."""

import numpy as np

from .phase import (
    booked_generators,
    cell,
    chart,
    delivery,
    operator_state_tables,
    propagate,
    records,
    run,
    slopes,
)


def test_unconditional_chart_derivatives():
    g, _ = chart()
    h = booked_generators()
    blades = np.asarray([np.asarray(b, complex) for _, b in cell.probe_blades()])
    charts = np.array(operator_state_tables()[0])[30:31]
    groups = records(g)
    for active, held in ((0, 0), (1, 0), (1, 1)):
        miss, d = propagate(g, active, held)
        a = active * cell.Q**2 / 108
        p = np.exp(-1j * (a + held * cell.reference_prices() / 108))
        np.testing.assert_allclose(d, p * np.cos(a), atol=1e-13, rtol=0)
        np.testing.assert_allclose(miss, p * np.sin(a), atol=1e-13, rtol=0)
        ds = slopes(charts, h, d, groups, blades)

        def sample(t):
            pulse = np.eye(5) + 1j * np.sin(t) * h + (np.cos(t) - 1) * (h @ h)
            raw = pulse @ charts[0]
            return [
                delivery.detect(x, d, blades) for x in (raw, charts[0].conj().T @ raw)
            ]

        eps = 1e-5
        for x, y, truth in zip(sample(eps), sample(-eps), ds, strict=True):
            np.testing.assert_allclose(
                (x - y) / (2 * eps), truth[0], atol=5e-10, rtol=0
            )


def test_phase_ranks():
    data = run()
    assert data["port_rank"] == 12
    for key in ("baseline", "active_only", "all_six"):
        rec = data[key]
        assert rec["probabilities"] == 904320
        assert rec["pulled_generator_rank"] == 12
        assert rec["pooled_slopes"]["rank"] == [12, 12, 12]
        assert rec["signed"]["rank"][-1] == 12
        if key == "baseline":
            assert rec["chart_slopes"]["rank"] == [5, 10, 11]
            assert rec["largest_change"] < 5e-12
        else:
            assert rec["chart_slopes"]["rank"] == rec["signed"]["rank"] == [10, 10, 12]
            assert abs(rec["mean_arrival"] - 0.9985628842971173) < 1e-12
            assert rec["chart_slopes"]["joint_min"] > 0.0017
    assert 0.01587 < data["active_only"]["largest_change"] < 0.01588
    assert 0.01919 < data["all_six"]["largest_change"] < 0.01920
