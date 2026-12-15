"""Compare independent detectors and check sufficient entrywise tolerances."""

import json
from math import sqrt

import numpy as np

from . import range_dimension as r


def test_charge_and_signed_pairs():
    receipt = json.loads(r.FILE.read_bytes())
    assert r.report() == receipt
    base = r.FILE.parents[1] / "row_26"
    swaps = json.loads((base / "neutral_collision.json").read_bytes())
    rates = json.loads((base / "response_ranges.json").read_bytes())
    c = r.signs(swaps)
    # Suppress the imaginary products. Only three real coordinates survive.
    assert np.linalg.svd(r.signs(swaps, phase=False), compute_uv=False)[-1] < 1e-12
    for panel in rates["fields"].values():
        x = np.array([panel["arms"][s]["coordinates"] for s in r.NAMES])
        np.testing.assert_allclose(
            x @ np.diag([1, -1, -1, -1]) @ x.T / 2, c, atol=2e-10, rtol=0
        )
        # Build the three displacements from the charge data alone.
        a, b, y, z = x.T
        h = np.sqrt(a * a - b * b - y * y - z * z)
        sites = np.column_stack((b, -y, h)) / (a - z)[:, None]
        g = sites[1:] - sites[0]
        np.testing.assert_allclose(
            np.linalg.eigvalsh(g @ g.T),
            receipt["euclidean_gram_eigenvalues"],
            atol=1e-9,
            rtol=0,
        )
    assert abs(np.linalg.det(r.geometry(c)) + 15 / 512) < 1e-10


def test_rank_margins():
    row = r.report()
    assert row["control_max_sigma4"] < 2e-10
    assert (
        np.min(row["terminal_sigma4_fields_zero_minus_one"])
        > 0.000676
        > 4 * sqrt(32) * 1e-5
    )
    e = 1e-4
    assert min(map(abs, row["sign_eigenvalues"])) > 0.00625 > 4 * (11 * e + 6 * e**2)
    assert min(map(abs, row["cosh_eigenvalues"])) > 0.0266
    delta = 0.004
    m = row["response_minimum"]
    assert (
        row["euclidean_gram_eigenvalues"][0] > 0.137 > 4.5 * delta / (m * (m - delta))
    )
