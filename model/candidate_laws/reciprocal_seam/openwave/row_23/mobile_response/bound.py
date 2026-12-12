"""Exact tests of the lowest-line prediction on the unbounded winding ladder."""

from fractions import Fraction as F
from math import ceil, floor

D = 10**11
SIZE = 24
WINDOWS = [(64, F(1)), (128, F(1)), (64, F(1, 2))]
GRID = [F(i, 10) for i in (2, 4, 7, 11)]
LINES = [
    [(-562721, -562720), (126902, 126904), (473766, 473768)],
    [(-673780, -673778), (-276375, -276372), (36922, 36928)],
]


def potential(n, j):
    w, r = divmod(n, 10)
    return F(10 * w * w + 2 * w * r + r, 2) - F(j * n, 3)


def count(e, bias, lower):
    p, q, flips = F(0), F(1), 0
    for n in range(-SIZE, SIZE + 1):
        v = potential(n, bias) - (F(1, 2) if lower and abs(n) == SIZE else 0)
        r = (v - e) * q - p / 4
        assert r
        flips += (q < 0) != (r < 0)
        p, q = q, r
    return flips


def certify(bias, approx):
    """A rational residual over the infinite matrix includes both leaked end hops."""
    windows = [(F(a, 10**6), F(b, 10**6)) for a, b in LINES[bias]]
    for i, (a, b) in enumerate(windows):
        assert count(a, bias, True) == i and count(b, bias, False) == i + 1
        # V >= n²/20 − |n|/3 is increasing outside [-24,24].
        assert F(25**2, 20) - F(25, 3) - F(3, 2) > b
    vec = []
    for index, pair in enumerate(approx):
        e, v = F(pair[0], D), [F(k, D) for k in pair[1]]
        assert len(v) == 2 * SIZE + 1
        assert windows[index][0] < e < windows[index][1]
        for k, (lo, hi) in enumerate(windows):
            if k != index:
                assert hi < e - F(1, 4) or lo > e + F(1, 4)
        assert abs(sum(x * x for x in v) - 1) < F(1, 10**9)
        residual = (v[0] ** 2 + v[-1] ** 2) / 4
        for n, left, x, right in zip(range(-SIZE, SIZE + 1), [0] + v, v, v[1:] + [0]):
            residual += ((potential(n, bias) - e) * x - (left + right) / 2) ** 2
        assert residual < F(1, 10**16)
        vec.append(v)
    g, h = vec
    # Both approximate vectors are within 1e-7 in norm of the true vectors
    # after independent choices of sign. The ground rms winding is below 10.
    m = abs(sum((i - SIZE) * x * y for i, (x, y) in enumerate(zip(g, h))))
    weak, strong = [(F(575, 1000), F(576, 1000)), (F(897, 1000), F(898, 1000))][bias]
    eps = F(4, 10**6)
    assert m > eps and (m - eps) ** 2 > weak and (m + eps) ** 2 < strong
    total = F([400, 431][bias], 1000)
    assert sum(x * y for x, y in zip(g, g[1:])) / 2 + eps < total
    gap = windows[1][0] - windows[0][1], windows[1][1] - windows[0][0]
    next_gap = windows[2][0] - windows[0][1]
    remainder = (total - gap[0] * weak) / next_gap
    assert remainder > 0
    return gap, weak, strong, remainder


def predict(bias, approx):
    (lo, hi), weak, strong, rest = certify(bias, approx)
    winner = GRID[2 - bias]
    forecasts = []
    for t, step in WINDOWS:

        def leak(z):
            x = step * z / 2
            assert 0 < x < 1
            return step / (x - x**3 / 6)

        toll = t * rest / 5
        delta = max(abs(winner - lo), abs(winner - hi))
        direct = t * (1 - (t * delta / 2) ** 2 / 6)
        lower = weak * (direct - leak(winner + lo)) / 10 - toll
        upper = max(
            strong * (leak(max(lo - f, f - hi)) + leak(lo + f)) / 10 + toll
            for f in GRID
            if f != winner
        )
        assert lower > upper
        forecasts.append(
            [t, float(step), floor(lower * 1000) / 1000, ceil(upper * 1000) / 1000]
        )
    return {
        "gap": [float(lo), float(hi)],
        "first_strength": [float(weak), float(strong)],
        "higher_strength_below": ceil(rest * 10**6) / 10**6,
        "winner": float(winner),
        "window_spacing_winner_min_rest_max": forecasts,
    }


def vectors(bias):
    """Numerics supply trial vectors only. All accepted inequalities use rationals."""
    import numpy as np

    v = [float(potential(i, bias)) for i in range(-SIZE, SIZE + 1)]
    h = np.diag(v)
    off = np.diag(np.full(2 * SIZE, -0.5), 1)
    e, states = np.linalg.eigh(h + off + off.T)
    return [
        [round(float(e[i]) * D), np.rint(D * states[:, i]).astype(int).tolist()]
        for i in (0, 1)
    ]


if __name__ == "__main__":
    import json

    for b in (0, 1):
        print(json.dumps(predict(b, vectors(b)), sort_keys=True))
