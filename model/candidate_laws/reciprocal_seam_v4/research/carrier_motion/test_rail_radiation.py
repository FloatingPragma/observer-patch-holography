"""Integrate the fields on both radial charts and check each translated impulse."""

import json

import sympy as sy

from . import rail_radiation as rr


def test_profiles():
    assert json.loads(json.dumps(rr.make())) == rr.read("rail_radiation")
    for h in rr.CHARTS.values():
        assert rr.radial_check(h, rr.profile(h), 72) < 1e-11
    u = sy.Symbol("u")
    f = (1 - u * u) ** 12
    a = sy.integrate(f.diff(u) ** 2, (u, -1, 1)) / rr.WIDTH
    assert 2 * a == rr.profile(0)[0][0]


def test_gains():
    _, full, lags, P, blocks = rr.apparatus()
    for scale in (sy.Rational(1, 3), sy.Integer(2)):
        # Interchange the order of translation and the angular pairing.
        for t in (1, 3, 7):
            answer = sum(
                ((lags[t] * w / scale) * scale for _, _, w in blocks), sy.zeros(9)
            )
            assert rr.simplify(P.T * answer * P) == full[t]
    assert rr.synthesize(blocks, lags, -8).is_zero_matrix
    assert (
        min(map(abs, rr.decode(rr.read("rail_layers")["eighth_direct"]).diagonal())) > 4
    )
