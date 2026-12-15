"""Check native propagation, the measured effects and the phase-only price inference."""

import json
from itertools import product

import numpy as np
import pytest

from . import gap_fringe as q
from . import gap_gradient
from .test_tagged_open import bounds

DATA = json.loads(q.OUT.read_bytes())


def test_signed_detector_and_unread_copy():
    rng = np.random.default_rng(664)
    c, a = rng.normal(size=(2, 6, 2)) + 1j * rng.normal(size=(2, 6, 2))
    c /= 12
    a /= 12
    readings = q.compare(c, a)
    for key, phase in (("x", 1), ("y", -1j)):
        plus = q.t.gram(c + phase * a) / 2
        minus = q.t.gram(c - phase * a) / 2
        assert q.t.facts(plus - minus) == readings[key]
        assert q.t.facts(plus + minus) == readings["accepted"]
    blank = np.zeros_like(c)
    copied = q.compare(np.vstack((c, blank)), np.vstack((blank, a)))
    assert copied["x"] == copied["y"] == [0] * 4
    assert copied["accepted"] == readings["accepted"]


def price_jumps(e, w):
    """Direct internal cut sums for L,C,R with all exterior contributions omitted."""
    terms = []
    for site in range(3):
        charges = [1, 1, 1]
        charges[site] = w
        terms.append(sum((e + sum(charges[:j])) ** 2 for j in (1, 2)))
    return terms[0] - terms[1], terms[2] - terms[1]


def test_common_field_and_countercontrol():
    for e, w in product(range(-6, 7), (-3, 0)):
        left, right = price_jumps(e, w)
        assert left == (w - 1) * (2 * e + w + 1)
        assert left + right == 2 * (1 - w)
        # A different field on the two arms spoils this inference.
        assert left + price_jumps(e + 1, w)[1] == 4 * (1 - w)


@pytest.mark.parametrize("label", "NP")
def test_freely_opened_fringe(label):
    holders, slots = q.release.n.chart()
    assert DATA["stops"] == [12, 13, 14] and DATA["scale"] == 10**12
    assert DATA["holders"] == holders[444:]
    assert DATA["incident_slots"] == slots[443:].tolist()
    assert max(slots[443:]) <= 4
    old = json.loads(gap_gradient.OUT.read_bytes())
    assert DATA["manifest"] == old["manifest"]
    raw = DATA[label]
    fresh = q.run(label, slots)

    def stack(data, key):
        return np.array([[[r[key] for r in order] for order in stop] for stop in data])

    for key in ("accepted", "x", "y"):
        np.testing.assert_allclose(stack(fresh, key), stack(raw, key), atol=2, rtol=0)
    accepted = stack(raw, "accepted")
    for j in (1, 2):
        np.testing.assert_array_equal(accepted[j], accepted[0])
    # Each accepted setting includes the centre so adding both double-counts it.
    for i, x in enumerate(old[label]["strokes"][0]["minority"]):
        np.testing.assert_allclose(
            accepted[0, i].sum(0),
            np.add(x["frequency"], x["weak_centre"]),
            atol=2,
            rtol=0,
        )
    z = (stack(raw, "x") + 1j * stack(raw, "y")) / DATA["scale"]
    assert np.min(abs(z)) > 5.6e-6
    assert np.max(abs(z) - accepted / DATA["scale"]) < 2e-12
    for i in range(3):
        # The exterior field is fixed by the first triple's net and the parked end.
        upper = [(j == i) == (label == "N") for j in range(3)]
        e = (2 if upper[0] else -1) - 3 * (label == "P")
        w = 0 if upper[1] else -3
        d = np.asarray(price_jumps(e, w))
        np.testing.assert_allclose(
            z[1:, i], z[:-1, i] * np.exp(-1j * d[:, None] / 108), atol=2e-12, rtol=0
        )
        # Infer from data only, including the held third reading.
        joint = z[:, i].prod(axis=1)
        measured = -np.angle(joint[1:] / joint[:-1])
        np.testing.assert_allclose(measured, 2 * (1 - w) / 108, atol=5e-7, rtol=0)
    # Phase of the trace fixes a common real projection on the whole two-line ball.
    selected = z[:, 0 if label == "N" else 2]
    angle = np.angle(selected[..., :2].sum(axis=-1))
    x = (selected * np.exp(-1j * angle[..., None])).real
    assert np.min(bounds(x * DATA["scale"])[0]) > (1.35e-5 if label == "N" else 7.30e-6)
    assert np.min(abs(selected[..., 1])) > 2.82e-4


def test_resolution():
    # Numerical allowance per signed mean, then the four-probe amplification.
    floor = 7.30e-6 - 4 * np.sqrt(2) * 1e-8
    assert floor > 7.2e-6
    for radius, total in ((floor, 1e-8), (2.8e-4, 5e-7)):
        error = 2 * np.arcsin(np.sqrt(2) * total / radius)
        assert error < 0.0051
        assert 2 * error < 2 / 108
