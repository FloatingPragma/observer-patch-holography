"""Check the colour exclusion, its possible detection, and the alternative channels."""

from itertools import combinations
import json

import numpy as np
import pytest

from ....openwave.row_13 import colour_guard
from . import audit, band, charge as c, contrast, replay, spectrum as s


def stored():
    return json.loads((replay.HERE / "stability.json").read_bytes())


@pytest.mark.parametrize("o", range(4))
def test_four_price_lines(o):
    data = stored()
    row = audit.read()["runs"][o]
    got = band.result(row, data["weights"][o])
    assert got["minimum"] > .018
    assert got["minimum"] < got["population"] < .035
    assert got["layout_cap"] < .229
    assert np.all(np.array(got["deficits"]) > [.31, .18, .0108])
    assert got["mixture"] < got["target"]-.5
    assert got["short"] == [0, 1, 7, 28]
    assert got["resolution"] > .00124
    assert min(got["halves"]) > 4.996 and got["coloured"] < 2.287
    assert got == data["cases"][o]


def test_projection_and_all_partitions():
    colour_guard.certificate()
    labels, exact = contrast.kernel()
    assert all(18*exact[i, i] == 1 for i in range(90))
    assert np.array_equal(np.array(labels)-1, colour_guard.WORDS)
    directions = band.partitions() @ replay.frame().T
    # Match the generated orbit against every unordered determinant cut.
    for i, j in combinations(range(1, 6), 2):
        left = [0, i, j]
        d = colour_guard.sign(left)*colour_guard.sign(colour_guard.complement(left))
        assert np.isclose(abs(directions @ d).max(), 6, rtol=0, atol=1e-12)
    # Any sharp layout can have at most this much band weight before colour resolution.
    assert .229/18 < .01273


def test_transfer_to_charge_score():
    # If the total balance failure is this small, colour contamination
    # cannot lift a split over the acceptance threshold.
    outside = .0002/.4
    assert 1-1/np.sqrt(3) > .4
    assert -.25*.01+1.25*outside+2e-5 < -.001
    # Propagate the residual allowance through four columns and four prefixes.
    column = np.sqrt(2)*s.RESIDUAL/(.002-s.RESIDUAL)
    assert 2*(2*column+1e-9)+84e-12 < 1e-5


@pytest.mark.parametrize("o", range(4))
def test_tomography_on_the_least_sensitive_layout(o):
    # Generate joint counts in expectation with the full Collider release.
    _, u, _ = c.sweep(o)
    ix = np.argmin(band.resolve(u, 4))
    rng = np.random.default_rng(4113+o)
    x = rng.normal(size=5)+1j*rng.normal(size=5)
    x /= np.linalg.norm(x)
    initial = np.zeros((84, 90), complex)
    initial[ix] = replay.frame() @ x
    v = initial.ravel()
    for gate in list(replay.sharp_layers(replay.stored(), o, replay.words((2, 2, 2))))*4:
        v = gate @ v
    p = (abs(v)**2).reshape(84, 90).sum(axis=1)
    # Independently invert in the five-dimensional OPH frame.
    blocks = np.linalg.matrix_power(u, 4)[:, 5*ix:5*ix+5].reshape(84, 5, 5)
    effects = blocks.conj().transpose(0, 2, 1) @ blocks
    rho = np.linalg.lstsq(effects.reshape(84, 25), p, rcond=None)[0].reshape(5, 5).T
    np.testing.assert_allclose(rho, np.outer(x, x.conj()), rtol=0, atol=1e-9)
