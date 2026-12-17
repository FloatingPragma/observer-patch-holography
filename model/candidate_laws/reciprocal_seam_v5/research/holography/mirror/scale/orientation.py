"""Use a second arm to orient a projective clock without synchronising origins."""

import itertools
from math import acosh, expm1, log, sqrt

import numpy as np
from flint import arb, ctx

from . import readings as r
from . import scale as s


def clock(K, t, a, w):
    """Four consecutive marks at one station. Compatible equal proper steps give 2+2cosh h."""
    i, j, k, l = [a + 2 * n for n in range(t, t + 4)]
    vals = [abs(K[x][y]) for x, y in [(i, j), (k, l), (i, k), (j, l)]]
    if any(z.contains(0) for z in vals):
        return None
    b, c, d, e = vals
    z = (b * c / (d * e)).sqrt()
    return z.sqrt() if w == 2 else z


def screen(K, w):
    windows = []
    for t in range(9):
        clocks = [clock(K, t, i, w) for i in [0, 1]]
        c = [z for z in clocks if z is not None]
        lower = max([arb(4)] + [z.lower() for z in c], key=float)
        upper = [z.upper() for z in c]
        steps = [s.quartet(K, j, j + 1, w) for j in range(t, t + 3)]
        ratios = []
        for a, b in itertools.pairwise(steps):
            if a and b:
                z = a[0] / b[0]
                ratios.append(z)
                upper.append((2 + z + 1 / z).upper())
        # Necessary for equal proper periods, arbitrary relative clock origins
        # and spacelike comparisons across the two matched arms.
        invalid = any(q < lower for q in upper) or (
            any(z < 1 for z in ratios) and any(z > 1 for z in ratios)
        )
        windows.append(bool(invalid))
    return windows


def report():
    with ctx.workprec(128):
        data = r.read("forecast")
        result = {}
        for label, held in [("central", False), ("arms", True)]:
            if held:
                values = [s.row(y, r.SHOTS, [12000] * 300) for y in r.read("held")]
            else:
                values = [
                    s.row(y, data["unit"], b)
                    for y, b in zip(
                        data["predictions"], data["allowance_billionths"], strict=True
                    )
                ]
            rows = [s.covariance(v) for v in values]
            totals = []
            for w in (1, 2):
                tests = [screen(mat, w) for mat in rows]
                totals.append(
                    {
                        "windows": sum(map(sum, tests)),
                        "first": sum(int(c[0]) for c in tests),
                        "preparations": sum(int(any(c)) for c in tests),
                        "open_windows": [
                            [t + 1 for t, q in enumerate(v) if not q] for v in tests
                        ],
                    }
                )
            result[label] = totals
        return result


def control(h, offset, length, w):
    # Synthetic conformal field with arbitrary gains, no use of the guide gate.
    n = 4
    dates = [i + offset * j for i in range(n) for j in range(2)]
    eta = [-expm1(-h * t) / h if h else t for t in dates]
    gain = [(j + 3) / (10 - j) for j in range(2 * n)]
    K = np.zeros((2 * n, 2 * n))
    for i in range(2 * n):
        for j in range(i):
            d = length**2 * ((i - j) % 2) - (eta[i] - eta[j]) ** 2
            assert abs(d) > 0.01 and (i // 2 != j // 2 or d > 0)
            K[i, j] = K[j, i] = gain[i] * gain[j] / abs(d) ** w
    return K


def recover(K, w):
    """Exact model identities evaluated on separate designed numerical controls."""

    def D(i, j):
        return abs(K[i, j]) ** (-1 / w)

    def U(n):
        a, b, c, d = [2 * n + j for j in range(4)]
        return (D(a, c) * D(b, d) / D(a, b) / D(c, d)) ** 0.25

    C = sqrt(D(0, 4) * D(2, 6) / D(0, 2) / D(4, 6))
    ratio = U(0) / U(1)
    if abs(C - 4) < 1e-11:
        assert abs(ratio - 1) < 1e-11
        h = 0.0
    else:
        h = (1 if ratio > 1 else -1) * acosh(C / 2 - 1)
    X = np.array([-expm1(-h * n) / h if h else n for n in range(4)])

    def gains(side):
        def part(i, j):
            return D(2 * i + side, 2 * j + side) / (X[i] - X[j]) ** 2

        g = sqrt(part(0, 1) * part(0, 2) / part(1, 2))
        return np.array([g] + [part(0, k) / g for k in range(1, 4)])

    a, c = gains(0), gains(1)
    mixed = np.array(
        [[D(2 * i, 2 * j + 1) / a[i] / c[j] for j in range(4)] for i in range(4)]
    )
    S = mixed[0, 0]
    outcomes = []
    for sign in [-1, 1]:
        b = (S - X[1] ** 2 - sign * mixed[0, 1]) / (2 * X[1] - h * X[1] ** 2)
        q = 1 - h * b
        if q <= 0:
            continue
        if abs(abs(S - X**2 - b * (2 * X - h * X**2)) - mixed[0, :]).max() > 1e-8:
            continue
        offset = -log(q) / h if h else b
        length = sqrt(q * S + b * b)
        want = abs(length**2 - (X[:, None] - b - q * X[None, :]) ** 2) / q
        if (
            abs(want - mixed).max() < 1e-8
            and all(length > abs(x - b - q * x) for x in X)
            and all(
                abs(D(2 * i + k, 2 * j + k) - g[i] * g[j] * (X[i] - X[j]) ** 2) < 1e-8
                for k, g in enumerate([a, c])
                for i in range(4)
                for j in range(i)
            )
        ) and (not outcomes or abs(outcomes[0][0] - offset) > 1e-8):
            outcomes.append((offset, length))
    return h, outcomes


def controls():
    records = []
    for h in [0.12, -0.12, 0.0]:
        for w in [1, 2]:
            for offset in [0.23, -0.23]:
                K = control(h, offset, 2.7, w)
                # A second independent detector change at every event.
                extra = np.array([1.3, 0.7, 4, 0.2, 1.1, 2, 0.4, 3])
                K *= np.outer(extra, extra)
                rate, recovered = recover(K, w)
                assert abs(rate - h) < 1e-9 and len(recovered) == 1
                x, y = recovered[0]
                assert max(abs(x - offset), abs(y - 2.7)) < 1e-9
                K[6, 1] *= 1.02
                K[1, 6] = K[6, 1]
                assert recover(K, w)[1] == []
                records.append([w, round(rate, 9), round(x, 9), round(y, 9)])
    return records


if __name__ == "__main__":
    answer = report()
    r.write("controls", controls())
    r.write("orientation", answer)
    for panel, a in answer.items():
        print(panel, [{k: v for k, v in w.items() if k != "open_windows"} for w in a])
