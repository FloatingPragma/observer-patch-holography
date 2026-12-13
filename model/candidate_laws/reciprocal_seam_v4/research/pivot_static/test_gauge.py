"""Compare the continuous two-contact calculation with its analytic frequency."""

import json
import numpy as np
from .gauge import OUT, cell, chart, check, G, report, send


def test_exact_amplitudes():
    g, _ = chart()
    d = cell.Q**2 / 108
    w = np.sqrt(G**2 + d**2)
    for t in (0, 1, 2, 5, np.pi / (2 * w[-1])):
        stay, delivered = send(g, t)
        phase = np.exp(-1j * t * (G + d + cell.reference_prices() / 108))
        np.testing.assert_allclose(
            stay,
            phase * (np.cos(w * t) + 1j * d * np.sin(w * t) / w),
            rtol=0,
            atol=2e-13,
        )
        np.testing.assert_allclose(
            delivered, phase * 1j * G * np.sin(w * t) / w, rtol=0, atol=2e-13
        )


def test_static_detector():
    r = report()
    check(r, json.loads(OUT.read_text()))
    s = r["static"]
    assert s["probabilities"] == 904320
    assert s["signed"]["rank"][-1] == s["pulled_generator_rank"] == 12
    assert s["pooled_slopes"]["rank"] == [12] * 3
    assert 0.9976 < s["mean_arrival"] < 0.9977 and 0.0379 < s["largest_change"] < 0.038
    assert r["ceiling"][-1] < 0.989
    f = r["filtered"]
    assert f["signed"]["rank"] == [9, 10, 12]
    assert f["largest_joint_error"] < 5e-12
    assert abs(f["success"] + f["refusal"] + s["miss"] - 1) < 1e-12
