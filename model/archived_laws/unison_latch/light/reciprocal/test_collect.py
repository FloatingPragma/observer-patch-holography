"""Independent checks on the L1 paired threshold experiment."""

import gzip
import json

import numpy as np
import pytest

from ....chime import ports
from ....unison_knot import predict as pair
from . import collect


def test_only_first_two_requested_uniforms_change():
    base, ask, rays = collect.inputs()
    assert len(ask) == 29
    np.testing.assert_array_equal(ask[[11, 24]], [24, 62])
    np.testing.assert_array_equal(base[2][0, [24, 62]], [-1, -1])
    mid = np.array([0.125, 0.625])
    controls = collect.controls(ask, rays[0], mid)
    actual = controls["source"]([202612922, 638])
    rng = np.random.default_rng([202612922, 638])
    first = rng.random(29)
    first[[11, 24]] = mid
    np.testing.assert_array_equal(actual.random(29), first)
    for size in (29, 0, 10):
        np.testing.assert_array_equal(actual.random(size), rng.random(size))
    for w in (1, 2):
        for site in range(80):
            view = controls["instrument"](w, site)
            if w == 1 and site in (24, 62):
                np.testing.assert_array_equal(view, rays[0, int(site == 62)])
            else:
                assert view is None


def test_reject_wrong_step_and_missing_sign():
    bounds = np.tile([0.0, 1.0], (2, 1))
    hands = np.zeros((1, 80), int)
    with pytest.raises(ValueError):
        collect.narrow(bounds, dict(probe=[0.5, 0.5]), dict(hand=hands))
    hands[0, [24, 62]] = [1, -1]
    collect.narrow(bounds, dict(probe=[0.5, 0.5]), dict(hand=hands))
    np.testing.assert_array_equal(bounds, [[0.5, 1], [0, 0.5]])
    with pytest.raises(AssertionError):
        collect.narrow(bounds, dict(probe=[0.5, 0.5]), dict(hand=hands))


def columns(tape):
    """Use the two actual itineraries and diagonalize each Hermitian port."""
    np.testing.assert_array_equal(tape["lab"][0, [24, 62]], [[62, 2, 27], [24, 63, 21]])
    lo, hi = tape["lo"][0], tape["hi"][0]
    x, z = (lo + hi) / 2, (lo - hi) / 2
    incoming = z * np.sqrt((1 + 1 / (x * x + z * z)) / 3)

    def turn(port, angle):
        values, vectors = np.linalg.eigh(ports.H[port])
        return (vectors * np.exp(1j * angle * values)) @ vectors.conj().T

    # At 27 both hands turn by the outgoing angle then cross by the
    # incoming angle. The lower address receives the reverse rotation.
    angle = incoming[27] + z[27] / np.sqrt(3)
    first = pair._tick()[:, [0, 3]]
    left = turn(1, incoming[111]) @ turn(0, -incoming[29]) @ turn(5, -angle) @ first
    right = turn(0, -incoming[28]) @ turn(1, incoming[110]) @ turn(5, angle) @ first
    return left, right


def test_full_receipts_and_conditional_thresholds(collect_archive_replay):
    brackets = collect.read()
    assert brackets.shape == (4, 2, 2)
    np.testing.assert_array_equal(brackets[..., 1] - brackets[..., 0], 2.0**-22)
    book = json.loads(gzip.decompress(collect.BOOK.read_bytes()))
    assert len(book["cases"]) == 88
    assert all(len(row["seals"]) == 80 for row in book["cases"])
    (_, tape, _), _, settings = collect.inputs()
    left, right = columns(tape)
    joint = left @ np.array([[1, 1], [1, -1]]) @ right.T / 2
    for s, (a, b) in enumerate(settings):
        # Sharp triplet tests remove the doublet contribution. Directly
        # calculate both joint outcomes instead of assuming independence.
        p = abs(np.vdot(a, left[:, 0])) ** 2 / 2
        q = abs(np.vdot(b, right[:, 0])) ** 2 / 2
        both = abs(a.conj() @ joint @ b.conj()) ** 2
        assert abs(np.linalg.norm(a.conj() @ joint) ** 2 - p) < 1e-12
        assert abs(np.linalg.norm(joint @ b.conj()) ** 2 - q) < 1e-12
        assert abs(both - p * q) < 1e-12
        assert abs((q - both) / (1 - p) - q) < 1e-12
        if p > 1e-8:
            assert abs(both / p - q) < 1e-12
        lower, upper = brackets[s].T
        assert np.all(lower <= np.array([p, q]) + 1e-12)
        assert np.all(upper >= np.array([p, q]) - 1e-12)
