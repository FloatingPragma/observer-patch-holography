"""Can two equally challenged guides expose a record without a clean copy?"""

import json
from pathlib import Path

import numpy as np

from . import partner_kick as kick

HERE = Path(__file__).parent


def test_one_bit_at_any_of_the_61_stops():
    data = json.loads((HERE / "partner_kick.json").read_bytes())
    chart, _ = kick.guide.wiring()
    assert chart["holders"][100] == 4925
    n = kick.N
    cells = (np.arange(n) - kick.guide.X) // 2
    launches = iter(data["trials"])
    for f in (-1, 0):
        guide = kick.guide.Guide(chart["layers"], f)
        for profile, ray in zip(
            ("first", "second"), kick.modes.candidates(f, np.pi), strict=True
        ):
            for pitch in (0.001, -0.001):
                row = next(launches)
                assert (row["field"], row["profile"], row["pitch"]) == (
                    f,
                    profile,
                    pitch,
                )
                u = kick.impulse.spread(ray) * np.exp(1j * pitch * cells[:, None])
                v = guide.align(u, inverse=True)
                for t in range(61):
                    v[~kick.NEAR] = 0
                    # Two joint rates with the compact prefix. No calendar conversion.
                    left, right = (abs(v) ** 2).reshape(2, -1).sum(axis=1)
                    passed = left + right
                    assert abs(passed - row["stops"][t][-1]) < 2e-11
                    assert abs(left / passed - 0.5) < 0.0031
                    assert (left + 1e-4) ** 2 + (right + 1e-4) ** 2 < 0.493
                    if t < 60:
                        kick.step(v, guide, guide.layers[t % 5])
                assert passed**2 > 0.877
    assert next(launches, None) is None
    # Both pass and both pass with odd sign each tolerate .001 error.
    assert 0.877 - 0.003 > 0.504**2 + 0.496**2 + 2 * 0.752 * 0.248
    assert 0.877 > 0.504**2 + 0.496**2 + 2 * 0.75 * 0.25


def test_every_mobile_two_line_input():
    data = json.loads((HERE.parent / "row_13/singlet_cuts.json").read_bytes())
    for name, a, b in (("N", 0.333, 0.362), ("P", 0.303, 0.408)):
        assert len(data[name]["stops"]) == 4
        for row in data[name]["stops"]:
            x, y, r, i = np.array(row["split"]) / data["unit"]
            mean = (x + y) / 2
            radius = np.linalg.norm([(x - y) / 2, r - mean, i - mean])
            assert a + 2e-5 < mean - radius < mean + radius < b - 2e-5
        assert 0.001 / (1 - 2 * b) < 0.00544
        # t and u are any pair of eigenvalues in [a,b].
        for t in (a, b):
            for u in (a, b):
                assert (1 - t * u - (1 - t) * (1 - u)) / 4 > 0.1055


def test_same_pure_replacement_and_sharp_bound():
    # One answering branch or any coherent choice looks pure in both copies.
    yes = np.array([1.0, 0.0])
    x = np.sqrt([0.35, 0.65])
    for u in (yes, x):
        assert abs(np.vdot(u, u) ** 2 - 1) < 1e-14
    # A memory with two pointer states saturates the guessing inequality.
    for accuracy in (0.5, 0.75, 1.0):
        v = np.sqrt([accuracy, 1 - accuracy])
        rho = (np.outer(v, v) + np.outer(v[::-1], v[::-1])) / 2
        assert abs(np.trace(rho @ rho) - (0.5 + 2 * accuracy * (1 - accuracy))) < 1e-14
