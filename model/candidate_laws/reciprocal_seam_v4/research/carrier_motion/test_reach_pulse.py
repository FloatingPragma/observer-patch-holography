"""Independent checks of the finite gate and its physical interpretation."""

import gzip
import json

import numpy as np
import pytest
from scipy.integrate import quad

from . import reach_pulse as p
from . import reach_pulse_source as src


def test_hidden_positions_and_controls():
    raw = gzip.decompress(p.INPUT.read_bytes())
    t = json.loads(raw)
    result = p.run(raw)
    saved = json.loads((p.o.HERE / "reach_pulse.json").read_bytes())
    assert saved["raw_sha256"] == result["raw_sha256"]
    assert saved["manifest_sha256"] == src.MANIFEST
    assert result["leg_pilot_pairs"] == 47112
    np.testing.assert_allclose(
        result["projection"]["gram"], np.diag([3, 1, 1]), atol=4e-10, rtol=0
    )
    assert result["projection"]["sum_error"] < 0.000026
    assert result["projection"]["orthogonal_allowance"] < 0.00139
    for key in (
        "comparisons",
        "gates",
        "later_reply_excluded",
        "arithmetic_mean_excluded",
        "drop_extent_excluded",
        "report",
        "first_bins",
    ):
        assert result["held"][key] == saved["held"][key]
    h = result["held"]
    assert h["wait_ratio_lower_bound"] > 1.4142134
    assert h["largest_discrepancy"] < 0.01206
    assert result["electric"]["largest_position_discrepancy"] < 1e-9
    assert result["ordered"]["predicted_complex_ratios"] == 94224
    assert result["ordered"]["max_difference"] < 3e-12
    assert result["ordered"]["wrong_single_volume_ratio_difference"] > 0.059
    # No fifth response or electric input is available at inversion.
    raw = np.array(t["pool"])[t["scans"]] / t["digits"]
    x, i, s, f, m = p.predict(t["ids"], t["refs"], raw)
    y, _, _, _, v = p.predict(t["ids"], t["refs"], raw[:, :, ::-1, :])
    np.testing.assert_allclose(x, y, atol=5e-12, rtol=0)
    np.testing.assert_array_equal(m, v)
    t["spare"][1][2] = t["spare"][1][3]
    with pytest.raises(ValueError, match="Causal shape"):
        p.score(x, i, s, f, m, t)


def test_full_replay():
    original = json.loads(gzip.decompress(p.INPUT.read_bytes()))
    reproduced = json.loads(p.record())
    for k in (
        "ids",
        "refs",
        "requests",
        "bookings_sha256",
        "planar_sha256",
        "scans",
        "seed",
    ):
        assert original[k] == reproduced[k]
    np.testing.assert_allclose(original["pool"], reproduced["pool"], atol=2, rtol=0)
    np.testing.assert_allclose(original["spare"], reproduced["spare"], atol=3, rtol=0)


def test_disk_by_summing_individual_pairs():
    # At low resolution compute every combination explicitly with no
    # cumulative formula for the inner receiver or its last admissible bin.
    for a, b, s in (
        (0, 0, 11),
        (1, 3, 80),
        (3, 4, 109),
        (2, 8, 180),
        (7, 1, 181),
        (1, 7, 181),
    ):
        n = 32
        j = np.arange(1, 161)
        readings = [
            np.diff(np.sqrt(np.maximum(0, (np.arange(161) / n) ** 2 - r)))
            for r in (a, b)
        ]
        inside = (j[:, None] ** 2 + j**2) * 16 <= s * n**2
        answer = np.outer(*readings)[inside].sum()
        assert abs(answer - src.gate(a, b, s, n)) < 5e-13
        assert abs(answer - src.gate(b, a, s, n)) < 5e-13
        margin = 2 * np.sqrt(2 * s / 16) / n + 2 / n**2
        error = max(0, s / 16 - a - b) - 4 * answer / np.pi
        assert -1e-11 <= error <= margin


def test_continuous_transform_and_noninteger_delays():
    for a, b in ((0, 0), (1.738, 2.735), (10.0, 0.002)):
        for w in (2.0, 3.0 + 1.6j):
            # Each independent tail after t=sqrt(a+x^2).
            def integral(f):
                return sum(
                    k
                    * quad(
                        lambda x, part=part: part(f(x)),
                        0,
                        np.inf,
                        epsabs=1e-12,
                        epsrel=1e-12,
                    )[0]
                    for k, part in [(1, np.real), (1j, np.imag)]
                )

            arm = 2 / np.pi * integral(lambda x, w=w, a=a: 1 / (w * w + a + x * x))
            assert abs(arm - 1 / np.sqrt(w * w + a)) < 1e-11
            volume = integral(
                lambda x, w=w, a=a, b=b: x / (2 * (w * w + (a + b + x) / 2) ** 3)
            )
            assert abs(volume - 1 / (w * w + (a + b) / 2)) < 1e-11
        exposures = 1.123 * src.integrate(np.array([a, b])[:, None], np.array([24, 32]))
        measured, error = p.ranges(exposures)
        assert (abs(measured - [a, b]) <= error).all()
    with pytest.raises(ValueError, match="Missing"):
        p.ranges(np.array([[0.0, 0.0]]))


def test_why_the_later_detector_cannot_be_the_ruler():
    # Independent extraction. Compare the extremal witness with the
    # actual single sightings. One receiver is unchanged.
    tags, arms, targets = src.prepare()
    j = tags["ids"].index(21459)
    xy = arms[j] - targets[-1]
    vectors = xy @ np.array([[1.0, 0.0], [0.5, np.sqrt(0.75)]])
    np.testing.assert_allclose(
        np.linalg.norm(vectors, axis=1), [17.0, 0.0], atol=1e-12, rtol=0
    )
    # At the same centre and extent changes a misregistration can
    # suppress the final prediction by exchanging the pair at one end.
    x = arms - targets[-1, ::-1]
    y = arms - targets[-1]
    assert np.min(src.planar(x).sum(-1) - src.planar(y).sum(-1)) >= 415
