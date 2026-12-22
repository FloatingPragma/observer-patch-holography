"""Thread port design checks on receiver 0's booked L3 prefix."""

import json

import numpy as np

from . import port_test as pt


def test_constant_ray_and_random_angle():
    # A repeated non-extremal setting cannot resolve twelve directions.
    b = np.tile(pt.TEST[1].conj(), (150, 1))
    x = np.tile(pt.TEST[0], (150, 1))
    design = pt.design(b, x)
    assert design["raw"]["rank"] == design["fisher_factor"]["rank"] == 1
    _, q, _ = pt.response(b, x)
    # Three equally spaced phases integrate all harmonics through order 2.
    for s in range(12):
        expected = np.mean(
            [
                abs(b[0] @ pt.ports.pulse(s, theta) @ x[0]) ** 2
                for theta in np.arange(3) * 2 * np.pi / 3
            ]
        )
        np.testing.assert_allclose(q[:, s], expected, rtol=0, atol=1e-14)


def test_port_archive():
    saved = json.loads((pt.HERE / "ports.json").read_bytes())
    live = pt.report()
    for key in ("source", "active", "n", "plus", "threshold", "padding"):
        assert saved[key] == live[key]
    assert live["nominal_error"] < 1e-7 and live["port_error"] < 1e-7
    assert (live["n"], live["plus"]) == (150, 42)
    np.testing.assert_allclose(saved["expected"], live["expected"], rtol=0, atol=1e-9)
    for site, rank in [("opening", 7), ("cut", 12), ("detector", 7)]:
        assert live["design"][site]["difference_error"] < 1e-8
        for method in ("raw", "fisher_factor"):
            old = saved["design"][site][method]
            new = live["design"][site][method]
            assert old["rank"] == new["rank"] == rank
            np.testing.assert_allclose(
                old["singular"], new["singular"], rtol=0, atol=1e-9
            )
    assert [r["port"] for r in live["ports"] if not r["exceeds"]] == [6, 9]
    for i, (old, new) in enumerate(zip(saved["ports"], live["ports"], strict=True)):
        assert old["port"] == new["port"] == i
        assert old["exceeds"] == new["exceeds"] == (old["low"] > np.log(1200))
        assert old["low"] < old["high"]
        for name in ["low", "high"]:
            np.testing.assert_allclose(old[name], new[name], rtol=0, atol=1e-9)
