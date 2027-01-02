"""One attained ceiling versus four nearly attained ceilings, at observer 33."""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "direct.py"))
A, C, M = D["A"], D["C"], D["M"]
NAMES = ("A2", "B", "C", "D2")
L = A["WORK"]["log_bounds"](F(3, 2))
V = F(1, 5)


def evidence():
    both = []
    for (w, peers, first, _), orders, records in zip(
        C["SRC"]["captures"](),
        D["archive"]("advance.gz", A),
        D["archive"]("calls.gz", C),
        strict=True,
    ):
        cases = M["trials"](w, peers, first, orders, A["BUYERS"], A["orders"])
        start = {
            u: (first[u] + sum(line.count(i) for i in range(3))) % 3
            for u, line in w.items()
        }
        result = {}
        for name, periods, record in zip(
            C["NAMES"], C["PERIODS"], records, strict=True
        ):
            if name not in NAMES:
                continue
            k = NAMES.index(name)
            words = C["read"](name, periods, start, peers, record)
            counts = C["totals"](words)
            table = {a: F(n, sum(counts.values())) for a, n in counts.items()}
            rows = []
            for g, _, turns in cases[4 * k : 4 * k + 4]:
                assert tuple(map(F, g[4:], turns[4:])) == A["RATES"][k]
                rows.append((g[:4], turns[:4]))
            r = tuple(F(sum(word), len(word)) for word in words)
            result[k] = D["survey"](table, rows), rows, r
        both.append(result)
    assert len(both) == 2 and both[0] == both[1] and len(both[0]) == 4
    return both[0]


def area(q, t):
    # Same integration by parts as SURFACE, allowing trace and Q to vary separately.
    a = 3 * F(19, 20) ** 2
    r = (
        3 - a * q,
        -3 + 2 * a * q - a * a * V * t,
        1 - a * q + a * a * V * t - a**3 * V * V,
    )
    rho = F(4, 3)
    assert sum(abs(x) * rho**j for j, x in enumerate(r, 1)) < F(7, 8)
    coeff = [F(1)]
    for n in range(1, 160):
        coeff.append(
            sum(x * (2 * n + j) * coeff[n - j] for j, x in enumerate(r, 1) if j <= n)
            / (2 * n)
        )
    surface = slope = F(0)
    for n, w in enumerate(coeff):
        m2 = F(4, (2 * n + 5) * (2 * n + 7))
        m1 = m2 * F(4, 2 * n + 3)
        m0 = m1 * F(6, 2 * n + 1)
        da = q * m0 + 2 * a * V * t * m1 + 3 * a * a * V * V * m2
        dd = (m0 + a * V * m1) / 2
        if not n:
            a0, d0 = da, dd
        surface += w * da
        slope += w * dd
    tail = 23 / rho ** len(coeff)
    low = sum(6 * F(-1, 3) ** i / (2 * i + 1) for i in range(50))
    high = low + F(6, 101 * 3**50)

    def enclose(total, scale):
        lo = F(19, 20) * low * (total - tail * scale)
        hi = F(19, 20) * high * (total + tail * scale)
        assert 0 < lo < hi and hi - lo < F(1, 10**16)
        # Keep the rest of the interval arithmetic small.
        n = 10**17
        return F(int(lo * n), n), F(int(hi * n) + 1, n)

    return enclose(surface, a0), enclose(slope, d0)


def subtract(x, y):
    return x[0] - y[1], x[1] - y[0]


def ratio(x, y):
    assert min(x) > 0 and min(y) > 0
    return x[0] / y[1], x[1] / y[0]


def digit_check(name, interval, lower, digits):
    lo, hi = interval
    assert F(lower, 10**digits) < lo <= hi < F(lower + 1, 10**digits), (
        name,
        float(lo),
        float(hi),
    )
    print(name, "between", lower, "and", lower + 1, f"in units of 10^-{digits}")


def calibrate(first, derivative):
    x, b, c = M["odds"](first)
    assert (x, b, c) == (F(25, 39), F(329, 381), F(17, 18))
    assert all(0 < g < 2 for g in A["RATES"][0])
    # Constant H, constant trace circle. The obtuse Q changes.
    s, p = 1 + x + c, (1 + x) * (1 + c)
    a, d = p + b * s, p + (1 + s) * (1 + b)
    n = p * (p - b) + b * b * (p - (s + 1) * (s - b))
    assert 8 * (x - c) * n / (d * (a + b) ** 3) == -F(
        11166274903228744, 2169528591369252435
    )
    # Fixed x, varying b at fixed V. Now the trace changes.
    assert 4 * (x * b + x * c + b * c) == 3 + 2 * (x + b + c)
    assert 4 * (b - c) / (4 * (x + b) - 2) == -F(2405, 29853)
    return ratio(L, derivative)


def midpoint_control(data):
    # No choice of the missing angle preserves the determinant by linear pooling.
    def shape(i, k):
        summary, rows, _ = data[i]
        b, a, c, d, e = (D["distance"](rows, u, v) for u, v in D["FIVE"])
        z = summary[2 + k][2]
        return b, a, c, (a + b - d) / 2, (a + c - e) / 2, z

    gaps = []
    for i, j in product(range(2), repeat=2):
        b, a, c, x, y, z = (
            (u + v) / 2 for u, v in zip(shape(0, i), shape(3, j), strict=True)
        )
        gaps.append(a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x - V)
    assert min(gaps) == gaps[0] == F(74934, 37907895035)
    print("Least A,D midpoint determinant excess", min(gaps))


def check():
    data = evidence()
    midpoint_control(data)
    ent, ar, lengths = {}, {}, {}
    for i, ((m, t, plus, minus), _, _) in data.items():
        # H minus the common constant (1-V) ln 2.
        ent[i] = tuple(m * bound for bound in L)
        for sign, (q, length, _) in zip("+-", (plus, minus), strict=True):
            ar[i, sign], slope = area(q, t)
            lengths[i, sign] = length
            if i == 0 and sign == "+":
                eta = calibrate(data[i][2], slope)
    digit_check("Local gain at A", eta, 15472549203, 11)
    assert all(ar[i, "+"][1] < ar[j, "-"][0] for i, j in product(range(4), repeat=2))
    assert len({v[0][1] for v in data.values()}) == 4

    def secant(i, si, j, sj):
        return ratio(subtract(ent[i], ent[j]), subtract(ar[j, sj], ar[i, si]))

    # D minus is larger in both readings than either A. D plus is smaller in area.
    assert ent[3][0] > ent[0][1]
    assert ar[3, "-"][0] > ar[0, "-"][1] and ar[3, "+"][1] < ar[0, "+"][0]
    for si, floor in zip("+-", (15472403315, 34033074), strict=True):
        lower = secant(3, "+", 0, si)
        digit_check("D+ to A" + si, lower, floor, 11)
        assert lower[1] < eta[0]
    for j, limits in [
        (1, (15482609541, 1989358275, 12857713237)),
        (2, (15495682330, 3990168809, 15157413613)),
    ]:
        for pair, limit in zip(("++", "+-", "--"), limits, strict=True):
            g = secant(0, pair[0], j, pair[1])
            digit_check("A to " + NAMES[j] + " " + pair, g, limit, 11)
            if pair == "++":
                assert g[0] > eta[1]
            else:
                assert g[1] < eta[0]

    for i in (1, 2, 3):
        # The actual work panels pass at the locally fixed gain, with positive slack.
        dH = subtract(ent[0], ent[i])
        da = subtract(ar[0, "+"], ar[i, "+"])
        edges = [x * y for x in eta for y in da]
        slack = dH[0] + min(edges), dH[1] + max(edges)
        digit_check(
            "A tangent slack at " + NAMES[i],
            slack,
            {1: 1030585, 2: 5448745, 3: 216}[i],
            12,
        )

    def differences(signs):
        for i, j in combinations(range(4), 2):
            x = subtract(ar[j, signs[j]], ar[i, signs[i]])
            if x[1] < 0:
                i, j = j, i
                x = -x[1], -x[0]
            assert x[0] > 0
            yield x, subtract(ent[i], ent[j])

    def impossible(signs, eps):
        low = F(0)
        high = None
        for (a, b), (c, d) in differences(signs):
            if d + eps <= 0:
                return True
            low = max(low, (c - eps) / b)
            upper = (d + eps) / a
            high = upper if high is None else min(high, upper)
        return low > high

    def works(signs, eps, gain):
        for (a, b), (c, d) in differences(signs):
            assert gain * b - c < eps and d - gain * a < eps

    for signs in product("+-", repeat=4):
        lower = 135860160 if signs == tuple("++++") else 28367624674
        assert impossible(signs, F(lower, 10**14))
    works("++++", F(135860161, 10**14), F(1549553642396085, 10**16))
    works("----", F(28367624675, 10**14), F(15157413613870, 10**14))
    print("All 16 assignments checked for a common ceiling.")
    for i, name in enumerate(NAMES):
        read = D["distance"](data[i][1], 1, 3)
        assert read == lengths[i, "+"] < 1 < lengths[i, "-"]
        print(name, "held squared contrast", read)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
