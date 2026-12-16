"""Direct cut accounting and the two orientations of the escape test."""

import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import CHARGE_THIRDS, Sector
from . import two_barriers as ex


def test_sharp_launch_prices_and_range():
    _, times, _ = ex.packet.work_order.chart()

    def price(layout):
        charges = dict(zip(layout, [CHARGE_THIRDS[i] for i in (1, 5, 2)], strict=True))
        f, cost = -3, 0
        for i in range(4, 449):
            f += charges.get(i, 0)
            cost += f * f
        return cost

    assert price((220, 221, 222)) == price((346, 347, 446)) == 5605
    assert list(i for i in range(4, 449) if times[i] == 6) == [45]
    front = 222
    for t in range(778):
        front += int(times[front] == t % 7)
    assert front == 435


def test_certificate():
    data = ex.receipt()
    assert data == json.loads(ex.OUT.read_text())
    w = data["upper_trillionths"]
    assert max(w["terminal_amplitude"], w["reverse_amplitude"]) < 900_000_000
    cost = (
        max(w["cheap_left"], w["cheap_right"])
        + 8 * w["bypass_amplitude"]
        + 4 * w["wall_amplitude"]
    )
    assert cost < 91_000_000
    assert 0.002 + 1400 * (0.000092 + 2 * 0.0001) < 0.411


def test_meeting_slopes_in_both_orientations():
    def slopes(word):
        f = -3
        out = []
        for letter in word:
            g = f + CHARGE_THIRDS[letter]
            out.append(f * f - g * g)
            f = g
        return tuple(out)

    assert [slopes(w) for w in ((5, 1, 2), (1, 5, 2), (1, 2, 5))] == [
        (-27, 11, 9),
        (5, -21, 9),
        (5, 3, -15),
    ]
    # Multiply the reversed coordinate and electric contrast by -1.
    for rev, s in ((False, 65), (True, 48)):
        for w in ((5, 1, 2), (1, 5, 2), (1, 2, 5)):
            a, b, c = slopes(w[::-1])[::-1] if rev else slopes(w)
            # Left meeting involving L. A low spectator contradicts cheap.
            if w[-1] != 5:
                assert (a + b) * (s - 1) + c * 101 < -10
            # Right meeting. An unprotected left spectator contradicts cheap.
            if w[0] == 5:
                assert a * (s + 1) + (b + c) * 99 > 10
            else:
                assert a > 0 and (a + b + c) * 99 < -10


def test_native_product_and_both_collision_residuals():
    # Use the actual five links around the launch. Test on all input columns,
    # including coherences between left and right meetings on the same link.
    h, slots, _ = ex.packet.work_order.chart()
    names = h[218:224]
    edges = list(zip(names[:-1], names[1:], strict=True))
    trial = Sector(
        edges, dict(zip(names, [0, 0, 1, 5, 2, 0], strict=True)), [-3, -3, -2, -5, -4]
    )
    rows = np.array([[w[trial.owners.index(i)] for i in names] for w in trial.words])
    pos = np.array([np.flatnonzero(r) for r in rows])
    labels = np.take_along_axis(rows, pos, axis=1)
    x, y, z = pos.T
    identity = np.eye(6)
    same = (y[:, None] == y) & (labels[:, None] == labels).all(axis=2)

    def score(a, b):
        return a[x[:, None], x] * b[z[:, None], z] * same

    vec = np.exp(0.5j * np.arange(6) ** 2) / np.sqrt(6)
    tx = np.outer(vec, vec.conj())
    tz = tx.conj()
    cross = 0
    for t in set(slots[218:223]):
        active = np.flatnonzero(slots[218:223] == t)
        u = expm(-1j * trial._generator(active))
        left = np.isin(x, active) & (x + 1 == y)
        right = np.isin(y, active) & (y + 1 == z)

        def pull(b):
            a = b * np.diag(np.arange(6)) / 108
            for i in active:
                a[i : i + 2, i : i + 2] += np.pi / 4 * np.array([[1, -1], [-1, 1]])
            return expm(-1j * a)

        def diff(a, b):
            d = u.conj().T @ score(a, b) @ u
            for j in range(3):
                v = pull(-27 if j == 0 else 5)
                w = pull(-15 if j == 2 else 9)
                d -= score(v.conj().T @ a @ v, w.conj().T @ b @ w) * (labels[:, j] == 5)
            return d

        raw = diff(tx, tz)
        for omit, residual in (
            (right, diff(tx - identity, tz)),
            (left, diff(tx, tz - identity)),
        ):
            assert np.max(abs((raw - residual)[np.ix_(~omit, ~omit)])) < 1e-13
        assert np.max(abs(raw[np.ix_(left, right)]), initial=0) < 1e-13
        hit = left | right
        cross = max(cross, np.max(abs(raw[np.ix_(hit, ~hit)]), initial=0))
    assert cross > 1e-4
