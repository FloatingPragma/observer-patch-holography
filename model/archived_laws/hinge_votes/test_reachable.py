"""What reaches the hand with the receiver's first report fixed?"""

from collections import Counter
from itertools import product

import numpy as np
from flint import arb, arb_mat, ctx
from scipy.linalg import qr

from ..hinge import law
from ..hinge.screen import Screen
from . import journal, native_hand as hand
from .anticipate import opposite
from .test_gateway_algebra import multiply

motor = hand.motor


def test_dimension_bound():
    # Q = -sum D_k^2 in integer pairs for a + b*phi. Every motor commutes
    # with Q. Verify its three eigenvalues and multiplicities exactly.
    axes = list(zip(motor.A0.astype(object), motor.A1.astype(object), strict=True))
    q = tuple(-sum(m) for m in zip(*(multiply(d, d) for d in axes), strict=True))
    for d in axes:
        for x, y in zip(multiply(d, q), multiply(q, d), strict=True):
            assert np.array_equal(x, y)
    identity = np.eye(13, dtype=object)
    poly = identity, 0 * identity
    for a, b in [(144, 0), (16, 8), (24, 12)]:
        poly = multiply(poly, (q[0] - a * identity, q[1] - b * identity))
    assert not any(np.any(x) for x in poly)
    assert tuple(np.trace(x) for x in q) == (2 * 144 + 3 * 16 + 8 * 24, 3 * 8 + 8 * 12)
    # The two known hand vectors exhaust the 144 eigenspace. The motor
    # restrictions there are all equal and generate only a rotation plane.
    plane = np.array([[1] * 12 + [0], [0] * 12 + [1]], dtype=object).T
    assert np.array_equal(q[0] @ plane, 144 * plane)
    assert not np.any(q[1] @ plane)
    for a, b in axes:
        assert np.array_equal(a @ plane, plane @ np.array([[0, -1], [12, 0]]))
        assert not np.any(b @ plane)


def switches(s, home, origins):
    """GF(2) elimination. Each column is a switch and its tag reversals."""
    rows = {g: i for i, g in enumerate(origins)}
    assert len(rows) == len(origins)
    fixed = {home, *s.across[home]}
    basis = {}
    for h in range(s.n_homes):
        if h in fixed:
            continue
        v = sum(1 << rows[j] for j in (h, *s.across[h]) if j in rows)
        stars = 1 << h
        while v:
            pivot = v.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = v, stars
                break
            col, change = basis[pivot]
            v ^= col
            stars ^= change
        if len(basis) == len(rows):
            break
    return basis


def change_opening(s, home, op, arrivals, target):
    origins = [g for _, g, _ in arrivals]
    basis = switches(s, home, origins)
    difference = sum(
        1 << i
        for i, ((_, _, words), z) in enumerate(zip(arrivals, target, strict=True))
        if journal.tag(words) != z
    )
    change = 0
    while difference:
        column, stars = basis[difference.bit_length() - 1]
        change ^= stars
        difference ^= column
    for h in range(s.n_homes):
        if change >> h & 1:
            op = opposite(s, op, h)
    return op


def spanning(homes, third, negative):
    """Select a finite minor numerically. Certify it from the exact generators."""
    # The last two messages in the third shell can cancel on the last axis.
    # Choose just two possible exponents on each of the other two axes.
    axes = list(homes) * 2
    exps = [(-1, 1)] * 3 + [(-2, 0, 2)] * 3
    if third:
        a, _, _ = third
        assert third in ((3, 3, 2), (4, 3, 2))
        axes.extend(homes[:2])
        exps.extend([(-1, 1) if a % 2 else (0, 2), (-1, 1)])
    size = 9 + sum(third)
    orders = [o for o in product(*exps) if ((size - sum(o)) // 2) % 2 == negative]

    def form(order, powers):
        result = powers[axes[0], order[0]]
        for k, r in zip(axes[1:], order[1:], strict=True):
            result = (
                powers[k, r] * result
                if isinstance(result, arb_mat)
                else powers[k, r] @ result
            )
        return result

    pairs = {(k, r) for k, options in zip(axes, exps, strict=True) for r in options}
    powers = {(k, r): np.linalg.matrix_power(hand.pulse(k), r) for k, r in pairs}
    data = np.array([form(o, powers).ravel() for o in orders])
    take = qr(data.T, pivoting=True, mode="r")[1][:75]
    cols = qr(data[take], pivoting=True, mode="r")[1][:75]
    with ctx.workprec(256):
        golden = (1 + arb(5).sqrt()) / 2
        t = arb(str(motor.P)) - golden

        def exact(k, r):
            d = arb_mat(motor.A0[k].tolist()) + arb_mat(motor.A1[k].tolist()) * golden
            return (d * (r * t)).exp()

        powers = {(k, r): exact(k, r) for k, r in pairs}
        rows = []
        for i in take:
            w = form(orders[i], powers)
            rows.append([w[divmod(int(j), 13)] for j in cols])
        det = arb_mat(rows).det()
        assert det.is_finite() and abs(det) > 0


def test_reachable_operators():
    checked = set()
    counts = Counter()
    for level in range(3):
        s = Screen(level)
        op = law.opening(s, 14170920 + level)
        books = journal.settle(s, op)
        _, chart = hand.ports(s)
        for h, (book, t) in enumerate(zip(books, chart, strict=True)):
            orbit = min(tuple(g[k] for k in t) for g in hand.frames.turns)
            has_opposite = any(hand.frames.opposite[k] in t for k in t)
            stop = 3 if has_opposite else 2
            pages = book[1 : stop + 1]
            patterns = []
            for page in pages:
                slots = [k for k, _, _ in page.arrivals]
                assert slots == sorted(slots)
                patterns.append(tuple(slots.count(i) for i in range(3)))
            assert patterns[:2] == [(1, 1, 1), (2, 2, 2)]
            arrivals = sum((p.arrivals for p in pages), ())
            assert len(switches(s, h, [g for _, g, _ in arrivals])) == len(arrivals)
            counts[stop] += 1
            case = orbit, patterns[2] if has_opposite else ()
            if case not in checked:
                for negative in [0, 1]:
                    spanning(*case, negative)
                checked.add(case)
    assert counts == {2: 292, 3: 128}


def test_signed_strings_on_complete_releases():
    # One ordinary and one opposite-axis chart. Set every exponent from a
    # target sign string, then check it after a new settlement and deliveries.
    for level, h, stop in [(0, 0, 2), (1, 9, 3)]:
        s = Screen(level)
        op = law.opening(s, 14170920 + level)
        book = journal.settle(s, op)[h]
        t = hand.ports(s)[1][h]
        assert any(hand.frames.opposite[k] in t for k in t) == (stop == 3)
        seq = sum((p.arrivals for p in book[1 : stop + 1]), ())
        for sign in (-1, 1):
            target = [sign if i % 3 else -sign for i in range(len(seq))]
            new = change_opening(s, h, op, seq, target)
            other = journal.settle(s, new, reverse=True)[h]
            assert other[0] == book[0]
            actual = sum((p.arrivals for p in other[1 : stop + 1]), ())
            assert [(k, g) for k, g, _ in seq] == [(k, g) for k, g, _ in actual]
            assert [journal.tag(w) for k, g, w in actual] == target
