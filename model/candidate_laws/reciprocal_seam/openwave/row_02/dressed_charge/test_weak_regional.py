"""Regional reference, charge records and the held three-contact word."""

from itertools import permutations
from math import cos, log, pi

import numpy as np
import pytest

from . import weak_regional as r


@pytest.fixture(scope="module")
def result():
    return r.run()


def inside(x, interval):
    return interval[0] <= x <= interval[1]


def test_contiguous_orders_and_changed_guard():
    # A and C never meet. A double on either endpoint waits until B,
    # and a double on B meets the other member of the pair first.
    sites = (6, 0, 1)
    assert [r.ring.t.SITES[i] for i in sites] == [1553776928, 1553777120, 1553777123]
    accepted = {tuple(home[i] for i in sites): block for home, block in r.origins()}
    assert len(accepted) == len(r.origins()) == 7
    quiet = np.zeros((3, 3))
    for home in set(permutations((6, 0, 4))) | set(permutations((5, 4, 4))):
        if 5 in home:
            v = np.eye(3)[home.index(5)]
            # With an identity guard at every service, only these three
            # untouched homes can pass. All other home words keep their labels.
            quiet += np.outer(v, v)
        else:
            i, j = home.index(6), home.index(0)
            if abs(i-j) == 2:
                assert home not in accepted
                continue
            v = (np.eye(3)[i]-np.eye(3)[j])/np.sqrt(2)
        assert np.allclose(accepted[home], np.outer(v, v))
    assert np.array_equal(quiet, np.eye(3))
    for sign in (-1, 1):
        assert np.trace(quiet@r.probe(sign)) == pytest.approx(1)
    assert r.reference()[1] == pytest.approx(7**-11, abs=1e-22)


def test_log_and_missing_exchange(result):
    for case, w in (("ordinary", 1), ("biased", 2)):
        sigma, _ = r.reference(w)
        laplacian = np.array([[1, -1, 0], [-1, 2, -1], [0, -1, 1]])
        assert np.allclose(sigma, (np.eye(3)+w*w*laplacian)/(3+4*w*w))
        lam, axes = np.linalg.eigh(sigma)
        k = -(axes*np.log(lam))@axes.T
        assert np.allclose(np.array([np.outer(v, v) for v in axes.T]), r.instruments())
        delta = r.probe(1)-r.probe(-1)
        expected = log(1+w*w)-log(1+3*w*w)/3
        assert np.trace(k@delta) == pytest.approx(expected)
        assert inside(expected, result[case]["delta"])
        assert inside(expected, result[case]["direct"]["endpoint"])
        # Diagonal entries and both real and imaginary adjacent entries
        # are the same in both arms. Every one-contact compression misses.
        assert not any(delta[i, j] for i in range(3) for j in range(3) if abs(i-j) < 2)
        assert not any({6, 1} <= set(edge) for edge in r.sharp.EDGES)
        for edge in (0, 6):
            assert np.trace((np.eye(3)-r.contact(edge))@delta) == 0
        if w == 1:
            ab, bc = r.contact(6), r.contact(0)
            ac = ab@bc@ab
            price = (9*np.eye(3)-4*ab-4*bc-ac)/6
            assert np.allclose(k, log(7)*np.eye(3)-log(2)*price)


def test_charge_spectator(result):
    # The stationary rim has E_5 = 3/2. Only C adds a circulation of
    # three. One free record subtracts 1/3 on each rim link for C.
    angles = []
    for labels, key, extra in zip((r.WORDS[0], r.WORDS[2]), ("A", "C"), (0, 3), strict=True):
        field = r.field(labels)
        assert sum(field[:6]) == extra and field[11] == -1 and field[5] == 3/2
        e = 3/2-extra/9
        angle = -(-2*e+1-1)/108
        assert inside(angle, result["spectator"][key]["angle"])
        angles.append(angle)
    assert angles[0]-angles[1] == pytest.approx(1/162)
    for name in ("plus", "minus"):
        assert inside(sum(angles)/2, result["spectator"][name]["angle"])
    # The spectator also sees equal electric work and motion under a
    # common displacement if no endpoint label is exchanged.
    assert np.allclose(np.diag(r.probe(1)), np.diag(r.probe(-1)))


def test_hand_and_modular_timing(result):
    ab, bc = r.contact(6), r.contact(0)
    full = ab@bc@ab
    for case, w in (("ordinary", 1), ("biased", 2)):
        d = result[case]
        ratio = log(1+3*w*w)/log(1+w*w)
        assert inside(ratio, d["ratio"])
        assert inside(pi/log(1+w*w), d["modular_half"])
        assert inside(1/(3*log(1+w*w)), d["modular_per_hand"])
        assert inside(2*(1-cos(pi*ratio/3))/9, d["predicted_first_A"])
        assert inside(5/9+4*cos(pi*ratio)/9, d["predicted_B"])
        lam, axes = np.linalg.eigh(r.reference(w)[0])
        motion = (axes*np.exp(1j*pi*np.log(lam/lam[0])/log(1+w*w)))@axes.T
        assert np.allclose(motion, full) == (w == 1)
    assert result["biased"]["predicted_B"][1] < .69
    assert result["ordinary"]["predicted_first_A"][1] < .34
    route = result["route"]
    assert route["exits"][0][1] == [r.d.TRIALS, 0, 0]
    assert route["exits"][2][1] == [0, r.d.TRIALS, 0]
    for j in (6, 12, 18):
        assert inside(j*pi/6, route["hands"][j]["duration"])
    for coherent, marked in zip(route["records"], route["marked"], strict=True):
        assert coherent[0] == [r.d.TRIALS, 0, 0]
        for row in (coherent[1], *marked):
            assert row[2] == 0 and abs(row[0]/r.d.TRIALS-.5) < r.d.RADIUS
