import numpy as np
from . import bulk


def test_bulk_on_exact_coefficients():
    entries = [dict(power=1, energy=i + 0.5) for i in range(5)]
    d = dict(rate=entries, close=entries)
    for x in [-1, -0.3, 0.23, 1]:
        for a, b in [(-0.5, 0.3), (1.0, 1.1), (0.4, -0.7)]:
            r = bulk.evaluate(d, a, b, x)
            assert r["reconstruction_error"] < 1e-14
            reverse = bulk.evaluate(d, b, a, x)
            np.testing.assert_allclose(
                np.asarray(r["ds"]) * [1, -1], reverse["ds"], atol=1e-14
            )


def test_same_measured_spectrum_two_calibrations():
    r = bulk.run()
    assert len(r["pairs"]) == 10
    for row in r["pairs"]:
        np.testing.assert_allclose(
            np.asarray(row["ds"]) / row["weights"], row["static"]
        )
        assert row["reconstruction_error"] < 0.01
