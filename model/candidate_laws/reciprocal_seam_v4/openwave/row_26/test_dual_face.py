"""Cross-check on the full triple, held faces and direct six-word distances."""

import json
import numpy as np
import sympy as s
from . import dual_face as m

DATA = json.loads(m.OUT.read_bytes())


def test_rerun_and_controls():
    assert m.report() == DATA
    ratio = [s.Rational(17, 18), s.Rational(18, 17)]
    lo, hi = DATA["isotropic"]
    for k, r in zip(["volume2", "dual_volume2"], ratio, strict=True):
        assert s.Rational(hi[k]) / s.Rational(lo[k]) == r**3
    for f, cases in DATA["fixed"].items():
        for k in ["volume2", "dual_volume2"]:
            assert {a[k] for a in cases} == {lo[k]}
        vals = [
            [
                s.Rational(next(row[k] for row in a["faces"] if row["face"] == f))
                for a in cases
            ]
            for k in ("area2", "dual_area2", "determinant")
        ]
        a, b, p = vals
        assert a[0] < a[1] < a[2] and b[0] > b[1] > b[2] and p[0] < p[1] < p[2]
        for h, u, v in zip(m.HOLD, a, b, strict=True):
            assert u / a[1] == h**2 and v / b[1] == 1 / h**2
        for a in cases:
            g = s.Matrix([[s.Rational(w) for w in row] for row in a["gram"]])
            assert (g - s.eye(3) * s.Rational(46, 100)).is_positive_definite
            for read in a["faces"]:
                assert (
                    s.Rational(read["dual_area2"]) * g.det()
                    == 3 * (1 - s.Rational(read["determinant"])) / 8
                )


def test_full_marginals_and_detector():
    words = np.array(m.t.pair.WORDS) - 1
    # Launch after a full native sweep by supplying the inverse image of the
    # specified preparation. No interventions during the two visits.
    from itertools import pairwise
    from ...dynamics import Sector

    chart = DATA["chart"]
    order = np.argsort(chart["priorities"])
    path = chart["holders"]
    sector = Sector(
        [list(pairwise(path))[i] for i in order],
        dict(zip(path, m.t.pair.WORDS[0], strict=True)),
        [chart["field"][i] for i in order],
    )
    idx = [sector.owners.index(i) for i in path]
    perm = [m.t.pair.WORDS.index(tuple(w[i] for i in idx)) for w in sector.words]

    # Independent preimage from word operations, including all electric writes.
    def inverse(x):
        for i in (0, 2, 4, 1, 3):
            a = np.arange(6)
            a[i], a[i + 1] = a[i + 1], a[i]
            dest = [
                m.t.pair.WORDS.index(tuple(w[j] for j in a)) for w in m.t.pair.WORDS
            ]
            x = ((1 + 1j) * x + (1 - 1j) * x[dest]) / 2
        return x * np.exp(2j * 31 / 108)

    for h, data in zip(m.HOLD, DATA["fixed"]["012"], strict=True):
        v, w = m.ensemble(*m.dial(h), m.FACES[0])
        weights = np.array(w, float)
        x = np.array(v, complex)
        y = inverse(x)
        for j in range(len(weights)):
            np.testing.assert_allclose(
                sector.evolve(2, y[perm, j]), x[perm, j], atol=2e-13, rtol=0
            )
        # Partial trace without relying on the multiplicity reduction.
        full = np.zeros((729, len(weights)), complex)
        full[words @ (3 ** np.arange(5, -1, -1))] = x * np.sqrt(weights)
        b = full.reshape(27, -1)
        p = float(s.Rational(data["faces"][0]["determinant"]))
        actual = np.linalg.eigvalsh(b @ b.conj().T)
        np.testing.assert_allclose(
            actual, sorted([0] * 10 + [p] + [(1 - p) / 16] * 16), atol=1e-12
        )
        for row in data["faces"]:
            f = list(map(int, row["face"]))
            # Explicit determinant projector on the selected half.
            sign = np.zeros(27)
            for j in range(27):
                name = np.unravel_index(j, (3, 3, 3))
                sign[j] = m.t.pair.det(name, range(3)) / np.sqrt(6)
            rest = sorted(set(range(6)) - set(f))
            z = full.reshape((3,) * 6 + (-1,)).transpose(f + rest + [6]).reshape(27, -1)
            assert (
                abs(
                    np.linalg.norm(sign @ z) ** 2
                    - float(s.Rational(row["determinant"]))
                )
                < 1e-12
            )


def test_full_boundary():
    h = s.Symbol("h", positive=True)
    g = m.STAR
    n = m.signals(m.FACES[0])
    metric = g * (h * s.eye(3) + (1 / h**2 - h) * n * n.T / 3)
    assert s.cancel(metric.det() - g**3) == 0
    for k in (metric, metric.inv()):
        terms = [s.factor(m.size(k, f)) for f in m.FACES]
        total = 2 * sum(s.sqrt(y) for y in terms)
        assert s.simplify(total.diff(h).subs(h, 1)) == 0
        assert s.simplify(total.diff(h, 2).subs(h, 1)) > 0


def test_exchange_control():
    v, w = m.ensemble(m.R(1, 17), 0, m.FACES[0])
    right = m.t.pair.swap(v, 3, 4)
    words = np.array(m.t.pair.WORDS) - 1

    def marginals(q):
        x = np.zeros((729, len(w)))
        x[words @ (3 ** np.arange(5, -1, -1))] = np.array(q, float) * np.sqrt(
            np.array(w, float)
        )
        left = x.reshape(27, -1)
        other = x.reshape(27, 27, -1).transpose(1, 0, 2).reshape(27, -1)
        return np.stack([left @ left.T, other @ other.T])

    np.testing.assert_allclose(marginals(v), marginals(right), atol=2e-14)
    assert m.exchanged()["dual_volume_ratio_squared"] == "8/5"


def test_four_region_bound():
    q = m.R
    values = [m.signals(f) for f in m.FACES]
    assert sum((v * v.T for v in values), s.zeros(3)) == 4 * s.eye(3)
    for case in list(DATA["isotropic"]) + sum(DATA["fixed"].values(), []):
        g = s.Matrix([[q(w) for w in row] for row in case["gram"]])
        avg = sum(q(r["determinant"]) for r in case["faces"]) / 4
        assert avg == 1 - 2 * g.trace() / 3
        assert g.det() <= ((1 - avg) / 2) ** 3
        assert (g.det() == ((1 - avg) / 2) ** 3) == (g == s.eye(3) * g[0, 0])
