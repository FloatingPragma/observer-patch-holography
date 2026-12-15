"""Exact operator, spectral and finite-window checks for five_lapse."""

from itertools import permutations
import json

from flint import fmpq, fmpq_mat, nmod_mat, nmod_poly
import numpy as np
from scipy.sparse import eye

from . import five_lapse as m


def test_boundary_correction_and_wall_pressure():
    one = eye(243, format="csr")
    p = [(one - one[k]) / 2 for k in m.guide.SWAPS]
    t = [one - (1 + 1j) * z for z in p]
    u = one[m.guide.GRID.T.ravel()] @ t[1] @ t[3]
    f = t[2] @ t[3] @ t[0] @ t[1]
    assert not (f - u @ u).count_nonzero()

    def at(v, x):
        return v.conj().T @ x @ v

    q = [
        2 * p[0],
        p[1] + 2 * at(t[1], p[0]),
        p[1] + 2 * at(t[1], p[2]),
        p[3] + 2 * at(t[3], p[2]),
        2 * p[3],
    ]
    after = [q[4], q[2] + p[3] - p[1], q[3] + p[1] - p[3], q[0] + p[1], q[1] - p[1]]
    for x, y in zip(q, after, strict=True):
        assert not (at(u, x) - y).count_nonzero()
    y = (q[0] - q[1] + q[2] - q[3] + q[4]) / 2
    assert not (y + at(u, y) - p[3]).count_nonzero()
    x = 2 * p[3] - y / 2
    h = p[1] + at(u, p[1]) + (p[3] + at(u, p[3])) / 2
    assert not (q[2] - h - at(f, x) + x).count_nonzero()
    pressure = (q[2] + q[3] - 3 * p[1] - p[3]) / 2
    # The current response at site 2 agrees with the wall modulo a difference.
    assert not (pressure - q[2] + 2 * p[1] - (at(u, q[2]) - q[2]) / 2).count_nonzero()


def test_squared_sweep_does_not_merge_sectors():
    """The Gaussian-integer characteristic resultant is nonzero modulo 13."""
    prime = 13
    imag = 5
    poly = nmod_poly([1], prime)
    for stock in ("00000", "00001", "00011", "00012", "00112"):
        words = sorted(set(permutations(stock)))
        u = nmod_mat([[int(w == v[::-1]) for v in words] for w in words], prime)
        for j in (1, 3):

            def swap(v, j=j):
                return v[:j] + (v[j + 1], v[j]) + v[j + 2 :]

            u = u * nmod_mat(
                [
                    [int(w == v) + imag * int(w == swap(v)) for v in words]
                    for w in words
                ],
                prime,
            )
        poly *= u.charpoly()
    reverse = nmod_poly([(-1) ** j * v for j, v in enumerate(poly)], prime)
    assert poly.degree() == 66 and poly.gcd(reverse).degree() == 0


def uniform_bounds():
    """Exact finite differences in the S5 algebra, with no spectral-gap assumption."""
    words = list(permutations(range(5)))
    swaps = [tuple(range(i)) + (i + 1, i) + tuple(range(i + 2, 5)) for i in range(4)]
    left = [[words.index(tuple(s[j] for j in w)) for w in words] for s in swaps]
    right = [[words.index(tuple(w[j] for j in s)) for w in words] for s in swaps]

    def pull(x, order):
        for i in order[::-1]:
            a, b = left[i], right[i]
            x = (x + x[a][b] + 1j * (x[b] - x[a])) / 2
        return x

    def exact(v):
        n = np.rint(16 * v).astype(np.int64)
        assert np.array_equal(16 * v, n)
        return fmpq_mat(n.tolist())

    g = np.eye(120)
    order = m.VISITS
    phase = pull(g, order)
    d = exact(
        np.block([[phase.real, -phase.imag], [phase.imag, phase.real]]) - np.eye(240)
    )
    active = np.array(
        [
            pull((g[0] - g[words.index(swaps[j])]) / 2, order[:i])
            for i, j in enumerate(order)
        ]
    )
    values = active.T @ np.array([[1, 0], [0.5, 0.5], [0.5, 0.5], [1, 0]])
    target = exact(np.vstack([values.real, values.imag]))
    gram = d.transpose() * d
    lhs, rhs = gram * gram, gram * target
    rows, rank = fmpq_mat(
        [a + b for a, b in zip(lhs.tolist(), rhs.tolist(), strict=True)]
    ).rref()
    x = fmpq_mat(240, 2)
    for i in range(rank):
        j = next(j for j in range(240) if rows[i, j])
        for k in range(2):
            x[j, k] = rows[i, 240 + k]
    z = d.transpose() * x
    assert d * (target - d * z) == fmpq_mat(240, 2)
    return [sum(abs(z[i, k]) for i in range(240)) for k in range(2)]


def test_uniform_bounds():
    bounds = uniform_bounds()
    assert bounds[0] < fmpq(43, 40)
    assert bounds[1] < fmpq(3, 5)


def test_reference_and_marker_control():
    # Nonnegative static multipliers cannot recover arbitrary sharp input Q.
    for site, expected, q in [
        (4, [0, 0, 8, 4, 2, 1, 2], 0),
        (3, [0, 0, 8, 4, 2, 1, 10], 1),
    ]:
        marker = np.zeros(243)
        marker[3 ** (4 - site)] = 1
        row = m.trial(np.outer(marker, marker))
        rates = 3 - 4 * np.array(row[1:8]) / m.UNIT
        np.testing.assert_array_equal(16 * rates, expected)
        assert abs(m.readings(row)[0] - q) < 2e-9

    def check(x):
        row = m.trial(x)
        p, w, z, s = 3 - 4 * np.array(row[1:5]) / m.UNIT
        assert abs(w - z) + abs(p - s) < 1e-9
        assert abs(m.readings(row)[0] - 2 * p - w) < 2e-9
        assert abs(m.readings(row)[2] - 2 * p - w) < 1e-9

    for v in m.guide.m.modes():
        check(np.outer(v, v.conj()))
    check(np.eye(243) / 243)


def test_same_lotteries_and_persistent_contrast():
    saved = json.loads(m.OUT.read_text())["mean_over_first_sweeps"]
    original = json.loads(m.guide.m.OUT.read_text())
    records = m.report()["mean_over_first_sweeps"]
    for name, table in records.items():
        assert (
            abs(
                original["records"][name]["score"] / original["scale"]
                - m.readings(table["1"])[0]
            )
            < 2e-9
        )
        for age, row in table.items():
            np.testing.assert_allclose(row, saved[name][age], atol=1, rtol=0)
            assert abs(np.diff(m.readings(row)[:2])[0]) < 2e-9
            r, same = np.array(row[1:]).reshape(2, 7) / m.UNIT
            assert min(1 - same) >= 0.5
            np.testing.assert_allclose((1 - r) / (1 - same), 0.5, rtol=0, atol=2e-11)

    def contrast(n):
        return m.readings(records["difference"][str(n)]) - m.readings(
            records["sum"][str(n)]
        )

    assert records["difference"]["1"][1:4] == records["sum"]["1"][1:4]
    assert contrast(1)[0] > 0.0684 and contrast(1)[2] < -0.0109
    assert contrast(8)[0] < -0.0145
    eps = 1e-5
    _, _, h, w = contrast(512)
    assert h + 4.3 / 512 + 24 * eps < -0.010
    assert w - 2.4 / 512 - 8 * eps > 0.010


def test_live_angle_inversion():
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    for angle, value in [(np.pi / 4, 0.5), (np.pi / 6, 0.25), (3 * np.pi / 4, 0.5)]:
        same, repeat = m.instruments(angle)
        np.testing.assert_allclose(same, (np.eye(9) + swap) / 4, atol=2e-15, rtol=0)
        np.testing.assert_allclose(
            np.eye(9) - repeat, value * (np.eye(9) - same), atol=2e-15, rtol=0
        )
