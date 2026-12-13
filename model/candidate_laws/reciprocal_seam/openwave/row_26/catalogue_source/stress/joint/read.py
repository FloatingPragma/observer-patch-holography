"""One analogue sum versus the complete record on the six outside taps."""

from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import isqrt

from sympy import Matrix, ones, zeros
from ..capacity import channel
from ..total import read as material

p = material.price
base = material.BASE
SOURCE = (material.A, material.B)
OUT = (4, 7, 10, 11, 22, 23)
T = Matrix([[1, -1, -1], [1, 1, 0], [0, 0, 1]])
MENU = [(1234, 1246, 1573), (1234, 1241, 1573), (1241, 1246, 1573)]


def sqrt_bounds(x, n=10**7):
    x = Q(x)
    a = isqrt(x.numerator * n**2 // x.denominator)
    return Q(a, n), Q(a + 1, n)


def setup():
    patch, word, gradient, _ = channel.launch()
    edges = [(t[0], t[3]) for t in patch["taps"]]
    pulse, _ = material.patch()
    outside = tuple(
        j for j, e in enumerate(edges) if e in pulse and set(SOURCE).isdisjoint(e)
    )
    assert outside == OUT
    assert all(pulse[edges[j]] == Q(-1, 3) for j in OUT)
    pilot = p.send.step(patch, word)
    assert [171 * pilot[j] for j in OUT] == [0, 1, 1, 1, -1, -1]
    assert all(not gradient[j] and not word[j] for j in OUT + (6,))
    assert all(not q for j, q in enumerate(word) if edges[j] in pulse)
    assert pilot[6] == 0
    assert edges[6] == SOURCE
    return patch, [edges[j] for j in OUT]


def field(edges):
    sample = json.loads((p.HERE / "sample.json").read_bytes())[1]
    ids, lo, hi, _ = p.chart(sample, 5)
    contacts = edges + [SOURCE]
    incidence = Matrix([[(i == a) - (i == b) for i in ids] for a, b in contacts])
    assert incidence * (lo - hi) == zeros(7, len(ids))
    response = incidence * lo
    candidates = [i for i, key in enumerate(ids) if key not in SOURCE]
    columns = response[:, candidates]
    diff = columns - columns[:, 0] * ones(1, len(candidates))
    assert diff.T.nullspace() == [Matrix([Q(1, 4)] * 6 + [1])]
    assert diff[:6, :].rank() == 6
    saved = {}
    for selected in combinations(candidates, 3):
        colours = tuple(ids[i] - base for i in selected)
        r = -3 * response[:, ids.index(material.A)]
        for i in selected:
            r += response[:, i]
        assert sum(r[:6]) + 4 * r[6] == -3
        assert all((204 * x).q == 1 for x in r)
        saved[colours] = list(map(Q, r))
    assert set(ids) & {
        base + i for i in (1221, 1223, 1229, 1226, 1273, 1278, 1266)
    } == {base + 1223}
    available = {k: v for k, v in saved.items() if 1223 not in k}
    prices = {r[-1] for r in saved.values()}
    assert len(saved) == 816 and len(available) == 680
    assert prices == {r[-1] for r in available.values()} and len(prices) == 157
    shifts = [-3 - 4 * v + d for v in prices for d in (0, -2)]
    assert max(map(abs, shifts)) < 4
    return saved, dict(
        menus=len(saved),
        with_sender=len(available),
        voltages=len(prices),
        voltage_range=list(map(str, [min(prices), max(prices)])),
        sum_range=list(map(str, [min(shifts), max(shifts)])),
        rank=6,
    )


def moments(patch):
    assert patch["ids"][:4] == [77348, 77458, 77339, 77352]
    rows = [
        tuple(int(i == side) - int(i == r) for i in range(4))
        for side, r in zip(patch["left"], patch["right"], strict=True)
    ]
    C = Matrix(rows)
    sizes = patch["corners"][:4]
    assert sizes == [6, 6, 114, 6]
    assert patch["complete"] and [sum(abs(u) for u in C[:, i]) for i in range(4)] == [
        6,
        6,
        62,
        6,
    ]
    small = C[:, [0, 1, 3]]
    gram = small.T * small
    assert C[list(OUT), :] == Matrix(
        [[1, 0, 0, -1]] + [[0, 1, -1, 0]] * 3 + [[0, 0, 1, -1]] * 2
    )
    assert gram == Matrix([[6, 0, -1], [0, 6, -1], [-1, -1, 6]])
    J = [4, 10, 23]
    D = small[J, :]
    F = C[J, :]
    area = Matrix.diag(1, 1, 19, 1)
    L = C * area.inv() * F.T
    # Orthogonal projection onto face circulations on every completion.
    coefficients = gram.inv() * D.T
    assert C.T * small * coefficients == F.T
    M0 = D * coefficients
    M1 = L[J, :]
    M2 = L.T * L
    assert L * T[0, :].T == C * Matrix([1, -1, 0, 0])
    assert C.T * L * T[0, :].T == Matrix([6, -6, 0, 0])
    assert T * M1 * T.T[:, 0] == Matrix([2, 0, 0])
    return M0, M1, M2


def bounds(mm, v):
    """Quadratic Hermite minorant at 0,x,x and majorant at y,y,9."""
    mass, m, n = [Q((v.T * A * v)[0]) for A in mm]
    x = n / m
    y = (9 * m - n) / (9 * mass - m)
    assert 0 < y <= x < 9

    def f(u):
        return sqrt_bounds(81 * u / (1 - u / Q(36)))

    return (
        m * f(x)[0] / x,
        ((9 * mass - m) * f(y)[1] + (m - mass * y) * f(9)[1]) / (9 - y),
    )


def bins(maximum):
    # Single-Gaussian cross entropy against the code blank.
    width = Q(1, 171)
    cell = width**2 * ((Q(17, 2) + 2 * width) ** 2 + maximum**2) / (8 * 71**2)
    assert Q((128 - maximum) ** 2, 144) > 80
    return cell + Q(1, 10**25)


def compressed(mm):
    s0, s1 = bounds(mm, Matrix([1, 3, 2]))
    assert 71 < s0 < s1 < 72
    count = 171 * 256
    assert {i % count for i in range(-count // 2, count // 2)} == set(range(count))
    # Relative dilution and absolute quantization error.
    R = Q(16, 71)
    dilution = sqrt_bounds((2 + 4 * R + R**2) * Q(4, 9))[1] / 1023
    smallest = Q(4, 204 * 72)
    rounding = 2 * 12288 * (1 + 35 + 11) * Q(12, 2**52)
    assert rounding < Q(4, 10**9)
    error = dilution + (2 * bins(4) + rounding) / smallest
    assert (171 * 68 * 2**46) % 204 == 0 and 68 * 2**46 > 2**52
    assert error < Q(1, 500)
    return dict(
        variance=list(map(str, [s0, s1])),
        width=count,
        maximum_turns=count // 2,
        letters=count,
        local_bits=(count * 68 * 2**46 - 1).bit_length(),
        relative_error_less_than="1/500",
    )


def stationary(rows, mm, edges):
    from ..total.retained import read as held

    g, d = held.gradients()
    held.certificate(d)
    tours = held.tours(d)
    assert sum(k["tickets"] for k in tours) == 64

    def read(v):
        return sum(v[tuple(sorted(e))] * (1 if e[0] < e[1] else -1) for e in edges)

    change = read(g)
    shift = Q(3, 2) * read(d)
    assert change == -Q(50, 51) and shift == -Q(43, 34)
    work = g[SOURCE] / 12
    assert work == Q(25, 1224)
    gain = change * shift / work
    assert gain == Q(48 * 43, 34)
    for cols in material.MATCHED:
        key = tuple(sorted(i - base for i in cols))
        assert abs(sum(rows[key][:6])) < Q(7, 2)
    v = Matrix([1, 3, 2])
    mass = Q((v.T * mm[0] * v)[0])
    assert mass == Q(134, 51)
    assert Q(4, 3) * 54 * mass < (Q(55, 4) + Q(1, 100)) ** 2
    assert Q(4, 3) * 9 * Q(59, 204) * mass < (Q(28, 5) - abs(2 * shift)) ** 2
    pnorm = dnorm = 0
    for maximum, w, ex in [
        (Q(7, 2), 344, Q(6, 5)),
        (Q(173, 10), 64, 70),
        (Q(91, 10), 204, Q(13, 4)),
    ]:
        R = maximum**2 / 71
        term = partial = Q(1)
        for k in range(1, 25):
            term = term * R / k
            partial += term
        assert partial + term * R / (25 - R) < ex
        pnorm += Q(w + (204 if w == 344 else 0), 816) * sqrt_bounds(ex - 1)[1]
        dnorm += Q(140 if w == 344 else w, 408) * sqrt_bounds((1 + R) * ex / 71)[1]
    err = pnorm * dnorm * abs(change) / 1023 + 4 * bins(18) + Q(4, 10**9)
    assert err < Q(1, 1250)
    assert 72 * err < gain * work / 20
    return dict(
        sum_difference=str(change),
        service_minus_park=str(shift),
        work=str(work),
        gain=str(gain),
        blank_score_lower=str(gain * work / 72),
        absolute_error_less_than="1/1250",
        relative_error_less_than="1/20",
    )


def enclose(x, precision=10000):
    return [
        Q(x[0] * precision // 1, precision),
        Q(x[1] * precision // 1 + 1, precision),
    ]


def interval(mm):
    r, u, v = [x.T for x in (T[0, :], T[1, :], T[2, :])]
    h, a, c = [enclose(bounds(mm, z)) for z in (r, u, v)]
    assert h == enclose(sqrt_bounds(Q(324, 5)))
    plus, minus = bounds(mm, u + v), bounds(mm, u - v)
    b = enclose([(plus[i] - minus[1 - i]) / 4 for i in (0, 1)])
    dot = []
    for H, A, B, C in product(h, a, b, c):
        assert (H + A + 2 * abs(B) + C) / 4 < 8 and C < 8
        determinant = A * C - B * B
        assert determinant > 34
        dot.append(68 / H + (-60 * (2 * C - B) + 12 * (A - 2 * B)) / determinant)
    low = 68 / h[1] + (-120 * c[1] + 36 * b[0] + 12 * a[0]) / (a[0] * c[0] - b[1] ** 2)
    high = 68 / h[0] + (-120 * c[0] + 36 * b[1] + 12 * a[1]) / (a[1] * c[1] - b[0] ** 2)
    assert low <= min(dot) and high >= max(dot)
    return dict(h=h, a=a, b=b, c=c), enclose((-high / 1224, -low / 1224), 10**7)


def test_menu(rows, mm):
    m = [rows[c] for c in MENU]
    assert all(v[1] == v[2] == v[3] and v[4] == v[5] for v in m)
    assert [204 * v[-1] for v in m] == [-311, -306, -301]
    assert all(
        material.comparison([base + i for i in c])
        == material.comparison([base + i for i in MENU[0]])
        for c in MENU
    )
    idle = [Matrix([y[0], y[2], y[5]]) for y in m]
    contrast = idle[2] - idle[0]
    pulse = -ones(3, 1) / 3
    assert T * contrast * 204 == Matrix([-68, -60, 12])
    assert 3 * T * pulse == Matrix([1, -2, -1])
    work = (m[2][-1] - m[0][-1]) / 12
    assert work == Q(5, 1224)
    block, score = interval(mm)

    G = mm[1].inv() * Q(29, 100)

    def norm(v):
        return Q((v.T * G * v)[0])

    R = Q(9, 8)
    assert all(norm(y + w) < R for y in idle for w in (zeros(3, 1), pulse))
    assert G.trace() < Q(11, 10)
    assert norm(contrast) < Q(34, 1000) and norm(pulse) < Q(65, 1000)
    density = sqrt_bounds(norm(pulse) * norm(contrast) * (2 + 4 * R + R * R) * 4)[1] / 2
    dilution = density * sqrt_bounds(3)[1] / 1023
    bins = 2 * (Q(4, 8 * 204**2) + Q(1, 10**50))
    error = dilution + bins
    assert error < Q(1, 4000)
    assert score[1] + error < -Q(8, 10000)
    return dict(
        menu=list(map(list, MENU)),
        idle_204=[[int(y * 204) for y in x] for x in idle],
        covariance={k: list(map(str, v)) for k, v in block.items()},
        work=str(work),
        joint_blank_slope=list(map(str, score)),
        joint_error_below="1/4000",
        joint_code_slope_below="-1/1250",
    )


def run():
    patch, edges = setup()
    rows, scope = field(edges)
    mm = moments(patch)
    return dict(
        manifest_sha256=material.detector.r.PIN,
        edges=list(map(list, edges)),
        scope=scope,
        summed=compressed(mm),
        stationary=stationary(rows, mm, edges),
        comparison=test_menu(rows, mm),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep all replay assertions enabled")
    print(json.dumps(run(), indent=2))
