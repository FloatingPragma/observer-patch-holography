"""Exact post-hit ranks and absence of a time period in the colour sectors."""

import json
from fractions import Fraction

from flint import fmpz_mat

from ..echo.solve import calendar, paths
from .design import HERE, IX, N, open_data


def realify(z):
    # Top / bottom rows are the real / imaginary parts of the image.
    return fmpz_mat(
        [[int(t.real) for t in row] + [int(-t.imag) for t in row] for row in z]
        + [[int(t.imag) for t in row] + [int(t.real) for t in row] for row in z]
    )


def item(W):
    return [int(W[i, i]) for i in IX] + [int(W[i + N, i]) for i in IX]


def rank(rows):
    # Rows paired with their products by i represent the complex span over Q.
    m = fmpz_mat(rows + [[-z for z in r[N:]] + r[:N] for r in rows])
    r = m.rank()
    assert r % 2 == 0
    return r // 2


def exact():
    reg = open_data()[0]["registration"]
    rows = []
    I = realify([[int(i == j) for i in IX] for j in IX])
    for h in [0, 1]:
        slots, period = calendar(reg, h)
        first = paths(reg, h, 1112)[1]
        start = min(n for n in first.values() if n)
        U = I
        for n in range(start, start + period):
            D = [[2 * int(i == j) for i in IX] for j in IX]
            for k, t in slots.items():
                if t != n % period + 1:
                    continue
                _, a, b = reg["order"][k]
                i, j = reg["sites"].index(a), reg["sites"].index(b)
                D[i][i] = D[j][j] = 1 - 1j
                D[i][j] = D[j][i] = 1 + 1j
            U = realify(D) * U
        trace = [Fraction(sum(item(U)[k : k + N]), 2**period) for k in [0, N]]
        assert any(z.denominator > 1 for z in trace)
        # The 14 exchanges each have determinant -i.
        assert len(slots) == 14
        # Common nonzero scaling factors on a row do not affect rank.
        s = reg["sites"].index(1119)
        P = realify([[int(i == j == s) for i in IX] for j in IX])
        Q = I - P
        V = I
        step = U**5
        raw = []
        marked = []
        for _ in IX:
            raw.append(item(V))
            marked.append(item(step.transpose() * (P * V * P + Q * V * Q) * step))
            V = V * U
        rows.append(
            {
                "tree": h,
                "trace": [str(k) for k in trace],
                "raw": rank(raw),
                "marked": rank(marked),
            }
        )
    return rows


if __name__ == "__main__":
    (HERE / "ranks.json").write_text(json.dumps(exact(), indent=2) + "\n")
