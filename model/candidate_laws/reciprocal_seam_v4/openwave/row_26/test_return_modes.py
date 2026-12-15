"""Cross-check the one-holder record against disjoint comparisons and histograms."""

import json
from itertools import permutations
from flint import arb, ctx
import numpy as np
import sympy as sp

from . import return_modes as r, joint_regions as joint


def test_decoders_and_error_cost():
    assert json.loads(json.dumps(r.report())) == json.loads(r.OUT.read_bytes())
    bins, n = r.bins()
    assert list(n) == [3, 36, 90, 90, 60, 360, 90]
    assert bins.det() == sp.Rational(15625, 5509980288)
    C = r.moments()
    assert C.det()
    for key, (moment_error, bin_error) in {
        "one": (1483, 10847),
        "early": (1556, 11466),
        "other": (4543, 89278),
        "later": (74, 815),
    }.items():
        M = r.matrix(key)
        assert M.rank() == 7
        for response, bound in [(C, moment_error), (bins, bin_error)]:
            inv = response * M.inv()
            assert r.scale(inv) < bound
            assert inv * M == response
    # B first. Check the simple coefficients on the independent monitors.
    assert r.matrix("one")[:3, :] * C.inv() == sp.Matrix(
        [[1, 0, 0, 0, 0, 0, 0], [5, 1, 0, 0, 0, 0, 0], [37, 11, -6, 0, 0, 0, 0]]
    ).multiply_elementwise(
        sp.Matrix([[1] * 7, [sp.Rational(1, 8)] * 7, [sp.Rational(1, 80)] * 7])
    )
    assert r.readings()["B6"] == r.readings()["A6"]
    # Same local launch word frequencies of a uniform coherent product and
    # a maximally mixed product, different first return on an oriented probe.
    assert r.readings()["B1"][0] == sp.Rational(3, 4)
    assert r.readings()["B1"][-1] == sp.Rational(2, 3)


def draws(n):
    # One common random renaming of the colours for each whole launch.
    words = np.indices((3,) * n).reshape(n, -1).T
    return sp.Matrix(
        [
            sum(np.prod(v[words], axis=1) for v in map(np.array, permutations(row)))
            for row in r.TYPES
        ]
    ).T / (6 ** (n + 1))


def test_all_unmeasured_groups_and_entropy():
    probes = draws(6)
    five = draws(5)
    assert all(sum(v) == 1 for v in probes.T.tolist())
    for start, age in [("A", 7), ("B", 6)]:
        first, second = r.arms(start)
        delta = first / sum(first) - second / sum(second)
        assert five * delta == sp.zeros(243, 1)
        assert probes * delta != sp.zeros(729, 1)
        assert r.moments()[:5, :] * delta == sp.zeros(5, 1)
        for k in range(1, age):
            assert (r.readings()[start + str(k)] * delta)[0] == 0
        value = abs((r.readings()[start + str(age)] * delta)[0])
        assert value > sp.Rational(5 if start == "A" else 89, 10**7)
        assert abs((r.readings()["B16"] * delta)[0]) > sp.Rational(149, 10**6)
        with ctx.workprec(128):

            def hist(v):
                return [arb(int(x.p)) / int(x.q) for x in probes * v / sum(v)]

            p, q = hist(first), hist(second)
            assert min(p + q) > 0
            derivative = -sum(
                (a - b) * ((a + b) / 2).log() for a, b in zip(p, q, strict=True)
            )
            jump = sum(b * b.log() - a * a.log() for a, b in zip(p, q, strict=True))
            assert arb("-.00049") < derivative < arb("-.00043")
            assert arb("-.00049") < jump < arb("-.00042")
            H, n = r.bins()
            centre = H * (first + second) / (2 * sum(first))
            price = [
                -(arb(int(a.p)) / (int(a.q) * int(t))).log()
                for a, t in zip(centre, n, strict=True)
            ]
            for key, gain in [("one", 774), ("later", 200)]:
                T = H * r.matrix(key).inv()
                slopes = [
                    sum(
                        x * int(t.p) / int(t.q)
                        for x, t in zip(price, T[:, j], strict=True)
                    )
                    for j in range(1, 7)
                ]
                assert sum(abs(v) for v in slopes) < gain


def test_two_local_questions_on_a_fixed_inventory():
    # Unseen 222 launch, uniform on all words of that inventory, no product
    # factorization. Insert the first projector then propagate each amplitude
    # directly with the normalized exchange, including the wait positions.
    words = np.flatnonzero(np.all(r.patterns(r.SIX) == [2, 2, 2], axis=1))
    columns = np.eye(729)[:, words].reshape(3, 3, 3, 3, 3, 3, len(words))

    def read(z, target):
        return np.tensordot(z.conj(), target, axes=(0, 2))

    H = r.bins()[0]
    launch = H.inv()[:, 6]
    for start in ("B", "A"):
        matches = np.zeros(8)
        for v, w in joint.rays():
            U = (
                read(v, columns)[None, :, :, :, :, :, :]
                * v[:, None, None, None, None, None, None]
            )
            U = U.swapaxes(0, 2).swapaxes(0, 1)
            for k in range(8):
                if k:
                    for e in range((k + (start == "B")) % 2, 5, 2):
                        U = (U + 1j * U.swapaxes(e, e + 1)) / (1 + 1j)
                matches[k] += 3 * w * np.sum(abs(read(v, U)) ** 2) / len(words)
        for k in range(1, 8):
            predicted = float((r.readings()[start + str(k)] * launch)[0])
            assert abs(predicted - matches[k]) < 1e-13
        assert abs(matches[0] - 1) < 1e-13


def test_disjoint_comparison_instruments():
    # The terminal estimators implement swap and the real part of a cycle.
    pair = np.zeros((9, 9), complex)
    triple = np.zeros((27, 27), complex)
    for v, w in joint.rays():
        p = np.outer(v, v.conj())
        pair += w * 12 * np.kron(p, p)
        triple += w * 30 * np.kron(np.kron(p, p), p)
    ids = np.arange(27).reshape(3, 3, 3)
    swaps = [
        np.eye(27)[ids.swapaxes(i, j).ravel()] for i, j in [(0, 1), (1, 2), (2, 0)]
    ]
    cycle = swaps[0] @ swaps[1]
    np.testing.assert_allclose(
        pair - np.eye(9),
        np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()],
        atol=2e-14,
        rtol=0,
    )
    np.testing.assert_allclose(
        triple - (np.eye(27) + sum(swaps)) / 2,
        (cycle + cycle.T) / 2,
        atol=2e-14,
        rtol=0,
    )
