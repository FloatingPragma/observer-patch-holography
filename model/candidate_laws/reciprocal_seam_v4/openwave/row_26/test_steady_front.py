"""Local phase choices and terminal labels on the six-holder guide."""

from functools import lru_cache
from itertools import permutations

from flint import acb_mat, arb, ctx
import numpy as np
from sympy import Matrix, Rational

from . import ordered_reference as ref, outside_history as out
from . import six_way, steady_source as src, steady_window as w


def swap_left(a, b, g):
    if a == b:
        return g
    return w.LOC[tuple(b if x == a else a if x == b else x for x in w.GROUP[g])]


@lru_cache(maxsize=24)
def phase(sender, receiver, visits, first=0):
    # Pull back a ray test, writing each term as P_a G. G permutes site labels.
    y = np.zeros((2, 720, 6), dtype=np.int64)
    y[0, 0, receiver] = 1
    den = 6
    for time in reversed(range(visits)):
        for j in range((first + time) % 2, 5, 2):  # B first unless first=1
            left = y[:, w.LEFT[j]][:, :, w.SWAP[j]]
            comm = y[:, w.RIGHT[j]] - left
            y = y + left[:, w.RIGHT[j]] + np.stack([-comm[1], comm[0]])
            den *= 2
    # 2i [P_a G, P_sender], averaged on the twelve rays. Multiply by 6.
    z = np.zeros((2, 720), dtype=np.int64)
    for g, a in zip(*np.where(y.any(axis=0)), strict=True):
        v = np.array([-y[1, g, a], y[0, g, a]])
        for b, u in ((w.GROUP[g][sender], v), (sender, -v)):
            z[:, g] += (3 if a == b else 1) * u
            z[:, swap_left(a, b, g)] += u
    return z, den


def in_stock(stock, z):
    words = sorted(set(permutations(stock)))
    matrix = np.zeros((2, len(words), len(words)), dtype=np.int64)
    rev = np.argsort(w.GROUP, axis=1)
    ids = src.index(np.array(words))
    for j, row in enumerate(np.array(words)):
        target = np.searchsorted(ids, src.index(row[rev]))
        for k in range(2):
            np.add.at(matrix[k, :, j], target, z[k])
    return acb_mat(matrix[0].tolist()) + ref.acb(0, 1) * acb_mat(matrix[1].tolist())


def baseline():
    with ctx.workprec(384):
        z, den = phase(0, 5, 5)
        # Use the B cut of the ordered reference. Uniform term has zero trace.
        assert not np.any(z @ np.array([six_way.trace(p) for p in w.GROUP]))
        weights = ref.certificate()
        # Each stored nearest float has error below 10^-15 including enclosure.
        items = []
        for stock, centres in ref.MODES:
            eye, h, _ = ref.support(stock)
            detector = in_stock(stock, z) / den
            items.extend(x for (x,) in ref.traces(eye, h, [detector], centres))
        return sum(
            a * arb(b, "1e-15") for a, b in zip(items, weights[:-1], strict=True)
        )


@lru_cache(maxsize=2)
def changes(sender):
    z, den = phase(sender, 5 - sender, 5)
    # Return to the supplied input just before A.
    for j in (1, 3):
        z = w.twice(z, j)
        den *= 2
    row = Matrix((six_way.effects() @ z[0]).tolist()).T / (729 * den)
    x = out.moments()
    p = x[:, 0] @ z[0] - x[:, 1] @ z[1]
    extra = Matrix(
        [
            [
                Rational(int(y), 729 * den * 2 * 32 ** ((j + 1) // 2))
                for j, y in enumerate(p)
            ]
        ]
    )
    return row, extra


def test_causal_stops_and_backgrounds():
    assert abs(baseline() + arb(".045564607383789")) < arb("1e-13")
    for sender in (0, 5):
        for k in range(5):
            assert not phase(sender, 5 - sender, k)[0].any()
        row, slope = changes(sender)
        assert max(map(abs, row)) == Rational(169, 576)
        assert max(map(abs, row)) / 2048 < Rational(144, 10**6)
        assert (row * six_way.controls()["null"])[0] == (
            -1 if sender == 0 else 1
        ) * Rational(19, 1024)
        marks = {"total_fixed": 102260, "repeat_fixed": 59047, "score_fixed": -161892}
        for name, v in out.arms().items():
            assert (out.tables()[1] * v)[0] == 0
            delta = (slope * v)[0] / 32
            assert abs(delta) < Rational(162, 10**6)
            assert abs(delta * 10**9 - marks[name]) < 1


def test_adjacent_phase_and_its_matching_control():
    # Every active pair sees p-1/3. Reversing the phase signs negates it.
    for i in range(5):
        for sender, receiver in [(i, i + 1), (i + 1, i)]:
            y, den = phase(sender, receiver, 1, i % 2)
            wanted = np.zeros_like(y)
            wanted[0, 0] = 1
            wanted[0, w.LOC[w.SWAP[i]]] = -3
            np.testing.assert_array_equal(6 * y, den * wanted)


def test_detector_against_direct_label_pulses():
    # Each X is invariant, so one ordinary label suffices. Direct forward
    # launch at the initial cut, on either end (which waits through A).
    row = np.zeros((2, 15), complex)
    for ids in src.groups():
        words = src.WORDS[ids]
        swaps = {
            edge: np.searchsorted(ids, src.perm(words, *edge)) for edge in six_way.EDGES
        }
        u = src.active(words)[0]
        u = u @ u @ u
        for arm, sender in enumerate((0, 5)):
            y = u[words[:, 5 - sender] == 0]
            for sign in (-1, 1):
                v = (y * np.where(words[:, sender] == 0, sign * 1j, 1)).conj().T
                for k, matching in enumerate(six_way.PAIRS):
                    x = v
                    for edge in matching:
                        x = 3 * x[swaps[edge]] - x
                    row[arm, k] += sign * np.vdot(v, x)
    for k, sender in enumerate((0, 5)):
        exact = changes(sender)[0] * 729
        np.testing.assert_array_equal(row[k], np.asarray(exact, float).ravel())


def test_exact_flux_bound_and_held_direction():
    eye = np.eye(9)
    swap = eye[np.arange(9).reshape(3, 3).T.ravel()]
    t = (eye + 1j * swap) / (1 + 1j)
    a = np.diag([1, 0, 0])
    left, right = np.kron(a, np.eye(3)), np.kron(np.eye(3), a)
    diff = t.conj().T @ right @ t - right
    odd = left + right - 2 * left @ right
    np.testing.assert_array_equal(2 * diff @ diff, odd)
    np.testing.assert_array_equal(diff @ odd, diff)
    assert np.trace(diff) == 0 and np.trace(odd) == 4
    assert Rational(7, 5) ** 2 < 2
