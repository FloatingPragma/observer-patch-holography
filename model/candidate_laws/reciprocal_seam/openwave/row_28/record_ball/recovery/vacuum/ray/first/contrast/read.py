"""One-copy costs of selecting a home comparison by a freely arriving pulse."""

from fractions import Fraction as Q
from math import comb
from pathlib import Path
import json
import sympy as sy
from .. import read as first

HERE = Path(__file__).resolve().parent
S = 10**48
K = 500


def moments(g, f, n):
    # A/18 has spectrum inside [0,8/9] on the visible subspace.
    A = 18 * sy.eye(g.rows) - g
    u = sy.eye(g.rows)[:, f]
    # 18^j T_j(A/18) e_f.
    rows = [u, A * u]
    for _ in range(2, n):
        rows.append(2 * A * rows[-1] - 18**2 * rows[-2])
    # Shifted moments e_f' A^i e_f by sparse integer matvec.
    B = [[(j, int(a)) for j, a in enumerate(r) if a] for r in A.tolist()]
    x = [int(i == f) for i in range(len(B))]
    w = []
    for _ in range(K):
        w.append(x)
        for _ in range(2):
            x = [sum(a * x[j] for j, a in b) for b in B]
    val = [0] * n
    R = [[int(a) for a in v] for v in rows]
    den = 1
    for k, v in enumerate(w):
        c = 3 * comb(2 * k, k) * S
        for i, row in enumerate(R):
            val[i] += (
                c * sum(a * t for a, t in zip(row, v, strict=True)) // (den * 18**i)
            )
        den *= 4 * 18**2
    tail = 3 * Q(8, 9) ** (2 * K) / (1 - Q(8, 9) ** 2)
    assert tail < 1 / Q(S)
    return sy.Matrix(n, n, lambda i, j: val[abs(i - j)]) / S


def certify(c, f, delta):
    n = len(delta)
    g = c.T * c
    assert first.frequency(g, f).degree() == 25
    v = moments(g, f, n)
    # The visible root intervals are checked in first.record.
    bound = n * sy.Rational(K + 1, S)
    low = v - sy.eye(n) * bound
    high = v + sy.eye(n) * bound
    assert all(low[:i, :i].det() > 0 for i in range(1, n + 1))

    def cost(m):
        return delta.dot(m.inv() * delta) / 8

    lower, h = cost(high), cost(low)
    assert h - lower < sy.Rational(1, 10**25)
    # Fit no timing parameter. The same finite direction must achieve a
    # sufficiently large shift even under the covariance enclosure.
    w = v.inv() * delta
    assert w.dot(delta) ** 2 >= 8 * (lower - sy.Rational(1, 10**25)) * w.dot(high * w)
    return lower, h


def record():
    info = first.record()
    assert info == json.loads((first.HERE / "record.json").read_bytes())
    edges, loops, inc = first.ground.setup()
    c = sy.Matrix(inc.tolist())
    output = []
    for row, stop, cap in zip(info["receivers"], [5, 7], [74, 31], strict=True):
        f = row["face"]
        _, t, d = first.lab(c, edges, loops, row["owner"], f, row["seam"], stop + 1)
        costs = []
        for age in (t, stop - 1, stop):
            lower, u = certify(c, f, d[: age + 2, :])
            low = int(10**9 * lower)
            high = int(10**9 * u) + 1
            assert high == low + 1
            costs.append(dict(age=age, exponent=[low / 1e9, high / 1e9]))
            if age == t:
                # sqrt(1/2) < .707107.
                assert u < sy.Rational(cap, 1000) * sy.Rational(42893, 10**6)
            if age < stop:
                assert u < sy.Rational(43, 1000)
            else:
                assert lower > sy.Rational(285, 1000)
        copies = 116 if f == 6 else 541
        p0, p1 = [Q(str(x)) for x in row["ideal_click_interval"]]
        assert (1 - p1) ** (copies - 1) > Q(1, 2) > (1 - p0) ** copies
        output.append(
            dict(
                owner=row["owner"],
                history=costs,
                first_blank_retention_under=cap / 1000,
                first_for_three_quarters=stop,
                clean_copies_at_24=copies,
            )
        )
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        chart_sha256=info["chart_sha256"],
        receivers=output,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
