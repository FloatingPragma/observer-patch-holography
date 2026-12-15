"""Check independent whole-matching prices and one-sweep probability bounds."""

from itertools import permutations, product
import json
from math import sqrt

import numpy as np
import pytest

from . import credit_free as cf

DATA = json.loads(cf.OUT.read_bytes())
# credit_free.md allows 1e-13 per probability, stored in units of 1/SCALE.
# The centre and half-difference cost one such error each. Each other
# component costs two, so centre + Euclidean radius costs at most four.
RATE_UNITS = cf.SCALE // 10**13
FORM_ERROR = 4 * RATE_UNITS / cf.SCALE


def test_all_extra_vacancies_and_single_step():
    for side, order in (("N", (5, 4, 5)), ("P", (4, 4, 5))):
        q = 0 if side == "N" else 3
        endpoint = 12 if side == "N" else 56
        sign = 1 if side == "N" else -1
        for blocks in product(*(set(permutations((1, 1, z))) for z in order)):
            body = sum(blocks, ())
            charges = [1 if x == 1 else (-3 if x == 5 else 0) for x in body]
            fields = np.cumsum(charges) - q
            packed = 3 * q * q + int(fields @ fields)
            extra = fields**2 - q * q
            assert sign * (packed - endpoint) >= 0 and min(sign * extra) >= 0
            assert extra[2] == extra[5] == (1 if side == "N" else -8)
            if packed != endpoint:
                continue
            assert blocks[1] in ([(1, 4, 1)] if side == "N" else [(1, 1, 4), (4, 1, 1)])
            # Every extra vacancy off the two gaps must be on a zero-cost cut.
            j = [k for k, x in enumerate(body) if x == 1][2]
            assert fields[j if side == "N" else j - 1] == (0 if side == "N" else -1)
            assert (fields[j - 1] ** 2 - fields[j] ** 2) * sign == sign
    m = np.tril(np.full((4, 4), 2)) - np.eye(4)
    a = 26 * np.eye(4) - m.T @ m
    assert [round(np.linalg.det(a[:i, :i])) for i in range(1, 5)] == [
        13,
        121,
        741,
        11441,
    ]
    for d in (-1, 1):
        alpha = (cf.ROOT + d / 2) / cf.G
        assert 26 * (1 + alpha**2) < 53
        h = np.array([[cf.G, -cf.G], [-cf.G, cf.G + d]])
        e, v = np.linalg.eigh(h)
        # A pure low mode has both orders but no high price.
        assert abs(v[0, 0] / v[1, 0] - alpha) < 1e-13 and e[1] - e[0] > 169
        assert abs(v[0, 0]) ** 2 > 0.49


def minimum(data):
    a, b, x, y = np.array(data) / cf.SCALE
    m = (a + b) / 2
    return m - np.linalg.norm([a - m, x - m, y - m])


def check_rates(actual, reference):
    assert cf.SCALE == DATA["scale"] == 10**18
    assert len(actual) == len(reference) == 4
    assert max(abs(x - y) for x, y in zip(actual, reference, strict=True)) <= RATE_UNITS
    assert abs(minimum(actual) - minimum(reference)) <= FORM_ERROR


def test_rate_resolution():
    # A common offset shifts the minimum by the entire per-rate error.
    ref = DATA["N"]["original"]["least"]
    check_rates([x + RATE_UNITS for x in ref], ref)
    with pytest.raises(AssertionError):
        check_rates([x + RATE_UNITS + 1 for x in ref], ref)


def check_energies(side, w, r, y):
    """Read the whole D generator on the indicated event, without the edge formula."""
    pairs = [tuple(row) for row in cf.words(side)]
    words = pairs + [z[:5] + (z[6], z[5]) + z[7:] for z in pairs]
    idx = {tuple(z): i for i, z in enumerate(w)}
    ids = [idx[z] for z in words]
    h = np.diag(r[ids].astype(float))
    for i, z in enumerate(words):
        for k in (2, 5):
            peer = list(z)
            peer[k], peer[k + 1] = peer[k + 1], peer[k]
            # If identical positives meet, they are the first marked even pair.
            h[i, i] += cf.G
            h[i, words.index(tuple(peer))] -= cf.G
    e, v = np.linalg.eigh(h)
    data = DATA[side]
    assert abs(data["smallest"] - min(e)) < 1e-10
    assert (
        abs(data["upper_at_least"] - max(e) + (2 * cf.G if side == "N" else 0)) < 1e-10
    )
    at_floor = v[:, abs(e - min(e)) < 1e-9].T @ y[ids]
    return at_floor.conj().T @ at_floor


@pytest.mark.parametrize("side", "NP")
def test_terminal_reader(side):
    homes, slots = cf.credit.g.first.d.launch.n.chart()
    assert DATA["holders"] == homes[444:] and DATA["stop"] == 11
    w, r, y, source = cf.flight(side, slots)
    obs = cf.measure(side, w, r, y)
    low = obs["least"]
    np.testing.assert_allclose(
        check_energies(side, w, r, y), low.conj().T @ low, atol=1e-14, rtol=0
    )
    for key, z in obs.items():
        check_rates(cf.probe(z[:, :2]), DATA[side]["original"][key])
        if side == "N":
            check_rates(cf.probe(z[:, 2:] @ source), DATA[side]["G16"][key])
            assert (
                abs(np.linalg.norm(z[:, 2:]) - DATA[side]["G16_transfer"][key]) < 1e-10
            )
    for key, limit in zip(
        ("least", "upper"), ((2.7, 3.0) if side == "N" else (5.7, 1.4)), strict=True
    ):
        assert (
            sqrt(minimum(DATA[side]["original"][key]) - FORM_ERROR) - 1e-5
        ) ** 2 > limit * 1e-6
        if side == "N":
            norm = DATA["N"]["G16_transfer"][key] + 1e-10
            assert (
                sqrt(minimum(DATA["N"]["G16"][key]) - FORM_ERROR) - norm * 1e-5
            ) ** 2 > (7.8e-11 if key == "least" else 9e-10)


def test_held_high_frequency_and_phases():
    for side, delta in (("N", 1), ("P", -1)):
        row = DATA[side]["original"]
        alpha = (cf.ROOT + delta / 2) / cf.G
        x, y, hi = (np.asarray(row[k]) / cf.SCALE for k in ("edge", "peer", "upper"))
        floor = (np.sqrt(x) - alpha * np.sqrt(y)) ** 2 / (1 + alpha**2)
        assert np.all(hi > floor)
        if side == "N":
            assert 75e-6 < floor[0] < 76e-6
            assert 138e-6 < hi[0] < 139e-6
        # Erasing which-order coherence leaves x,y intact and changes the energy.
        assert not np.isclose(
            (x[0] + alpha**2 * y[0]) / (1 + alpha**2), hi[0], rtol=0, atol=1e-6
        )
