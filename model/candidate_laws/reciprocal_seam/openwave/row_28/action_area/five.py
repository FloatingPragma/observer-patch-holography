"""A one-rim upper certificate and removal controls, using only rational arithmetic."""

from fractions import Fraction as F
from math import comb, lcm
import json

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area import precision

from . import faces

TIMES = (4, 8, 12, 16, 20)
READINGS = (-3244, -586, 3304, -3693, 2024)
WEIGHTS = (-6999424, -21883249, -24690654, -13419731, -3066080)
DEN = 10**6
INTERCEPT = 3064000
# Each row gives five z numerators over 4096 and unnormalised masses.
CONTROLS = {
    4: (
        [182, 1442, 1443, 1853, 1854],
        [7436664, 20803576, 28605962, 23194256, 19959541],
    ),
    8: (
        [183, 1436, 1437, 1842, 1843],
        [12693728, 9487700, 33725252, 12405478, 31687842],
    ),
    12: (
        [180, 1384, 1385, 1805, 1806],
        [14171832, 4668923, 31430103, 49134598, 594545],
    ),
    16: (
        [158, 1249, 1250, 1766, 1767],
        [13686524, 3469347, 22430775, 31059461, 29353893],
    ),
    20: ([106, 107, 1168, 1778, 1779], [2121395, 9687926, 27507198, 8372516, 52310965]),
}


def polynomial(weights=WEIGHTS, intercept=INTERCEPT):
    """Power coefficients in x=1−z of DEN times (majorant - filter/π)."""
    w = dict(zip(TIMES, weights, strict=True))
    p = [intercept] + [0] * 67
    old, now = [1], [1]
    for t in range(21):
        nxt = [0] * (len(now) + 1)
        for j, c in enumerate(now):
            p[j] += 18 * w.get(t, 0) * c
            p[j + 1] -= 18 * w.get(t, 0) * c
            nxt[j + 1] += 2 * c
        for j, c in enumerate(old):
            nxt[j] -= c
        old, now = now, nxt
    for m, n in [(64, 69), (32, -37)]:
        for j, v in enumerate([1, -3, 3, -1]):
            p[m + j] -= (DEN // 8) * comb(m + 4, 4) * n * v
    return p


def certify(p):
    """Exact Bernstein test on [1/2,1], using de Casteljau bisection."""
    scale = lcm(*(comb(67, k) for k in range(68)))
    b = [
        sum(comb(j, k) * p[k] * (scale // comb(67, k)) for k in range(j + 1))
        for j in range(68)
    ]

    def visit(b, den, left):
        if min(b) >= 0:
            return 1
        assert left and min(b[0], b[-1]) >= 0
        return sum(visit(*part, left - 1) for part in precision.split(b, den))

    return visit(*precision.split(b, scale)[1], 20)


def witness(drop):
    grid, masses = CONTROLS[drop]
    assert min(masses) > 0 and min(grid) >= 0 and max(grid) <= 2048
    values = dict.fromkeys(TIMES, F(0))
    area = F(0)
    for k, n in zip(grid, masses, strict=True):
        z, prob = F(k, 4096), F(n, sum(masses))
        x = 1 - z
        area += prob * z**3 * (69 * comb(68, 4) * x**64 - 37 * comb(36, 4) * x**32) / 8
        old, now = 1, 1
        for t in range(21):
            if t in values:
                values[t] += 18 * prob * z * now
            old, now = now, 2 * x * now - old
    assert [
        t for t, v in zip(TIMES, READINGS, strict=True) if abs(1000 * values[t] - v) > 1
    ] == [drop]
    assert 3 * area > 6
    return int(3 * area)


def weighted(action, matched):
    """Calibrate the same five paths with positive integer multiplicities."""
    rows = action["commissioned"]
    factors = (6, 5, 5, 2, 2)
    electric = -2 * sum(m * F(a["phase"]) for m, a in zip(factors, rows, strict=True))
    assert electric == F(62, 54)
    graph = faces.act.geometry(None)[0]
    det = []
    for i in [faces.act.L, faces.act.HOME, faces.act.R]:
        q = [[0, 0], [0, 0]]
        for m, a in zip(factors, rows, strict=True):
            d = {(u, v): x for u, v, x in a["impulse"]}
            y = [d.get((i, j), 0) - d.get((j, i), 0) for j in sorted(graph[i])]
            assert len(y) == 3 and sum(y) == 0
            for j in range(2):
                for k in range(2):
                    q[j][k] += m * y[j] * y[k]
        det.append(q[0][0] * q[1][1] - q[0][1] ** 2)
    assert det == [52, 85, 52]
    # sqrt(85)+2 sqrt(52), with outward rounding
    lo, hi = F(23641, 1000), F(23642, 1000)
    assert (lo**2 - 293) ** 2 < 16 * 85 * 52 < (hi**2 - 293) ** 2
    pair = lo / (12 * electric), hi / (12 * electric)
    assert F(1715, 1000) < pair[0] < pair[1] < F(1716, 1000)
    low, high = matched["harmonic_millionths"]["64"]
    assert F(low, 10**6) < pair[0] < pair[1] < F(high, 10**6)
    return [str(x) for x in pair]


def check():
    matched = faces.compare()
    action = json.loads((faces.act.HERE / "record.json").read_bytes())
    record = json.loads(faces.paired.INPUT.read_bytes())
    (panel,) = [p for p in record["panels"] if p["face"] == 0]
    y = list(map(F, panel["electric"]))
    assert [round(1000 * y[t]) for t in TIMES] == list(READINGS)
    coeff = {a["face"]: F(a["magnetic_hessian"]) for a in action["commissioned"]}
    # Unit flux on face 0. Minimise the return cost over the four other faces.
    rest = sum(1 / v for j, v in coeff.items() if j)
    flux = {j: -1 / (v * rest) if j else F(1) for j, v in coeff.items()}
    assert len(flux) == 5 and sum(flux.values()) == 0
    cost = sum(coeff[j] * q * q for j, q in flux.items())
    lower = 3 / (2 * cost * F(matched["electric"]))
    assert cost == F(33, 5) and lower == F(135, 154)
    pieces = certify(polynomial())
    upper = (
        F(22, 7)
        * (
            INTERCEPT
            + sum(
                F(w * v + abs(w), 1000) for w, v in zip(WEIGHTS, READINGS, strict=True)
            )
        )
        / DEN
    )
    assert 0 < upper < F(1381, 1000) and upper**2 < 3 * lower**2
    return dict(
        bernstein_pieces=pieces,
        weighted_pair=weighted(action, matched),
        upper=str(upper),
        lower_in_sqrt3=str(lower),
        controls_above={j: witness(j) for j in TIMES},
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(check(), indent=2))
