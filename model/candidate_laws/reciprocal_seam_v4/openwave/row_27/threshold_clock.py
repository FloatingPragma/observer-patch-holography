"""Exact stationary optical clock limits from 42 directed journal thresholds."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

PANEL = Path(__file__).parent.parent / "slice202" / "ranges.json"
PIN = "a5e86b452c1ed78188ec8dc4837a34b5af91ecea6ae314af08c95a1dd912fe18"
OUT = Path(__file__).with_suffix(".json")
N = 10224
M = 10237
LOW = -F(M + 1, (N + 1) * M + M + 1)
HIGH = F(1 + F(M - N - 1, N + 1), M - 1)


def panel():
    b = PANEL.read_bytes()
    assert sha256(b).hexdigest() == PIN
    p = json.loads(b)
    return p["direct_records"], p["productive_ticks"]


def witness(D, sign, fraction=F(1)):
    """Limiting optical metric, or its convex combination with the direct thresholds."""
    if sign == 1:
        b = HIGH
        d = F(1, N + 1)
        k = [F(2, 5)] * 3
        o = [-1] * 3
    else:
        b = LOW
        d = ((M + 1) * b + 1) / M
        k = [F(13, 20), F(13, 20) - (1 - d) / 2, F(13, 20) - b]
        o = [d, 0, d + b]
    durations = [1] * 4 + [1 + fraction * u for u in (b, d, b)]
    start = [0] * 4 + [fraction * (a + t) for a, t in zip(k, o, strict=True)]
    distance = [row.copy() for row in D]
    for j in range(4, 7):
        for i in range(4):
            distance[i][j] = distance[j][i] = D[i][j] - fraction * k[j - 4]
    for i, j in ((5, 4), (4, 6), (5, 6)):
        distance[i][j] = distance[j][i] = distance[0][j] - distance[0][i]
    return durations, start, distance


def audit(D, L, model, limit=False):
    rate, t, d = model
    assert min(rate) > 0 and rate[0] == 1 and t[0] == 0
    for i, j, k in permutations(range(7), 3):
        assert d[i][j] <= d[i][k] + d[k][j], (i, j, k)
    for i, j in permutations(range(7), 2):
        assert d[i][j] == d[j][i] and d[i][j] > 0
        for delta in (D[i][j], D[i][j] - 1):
            for n in (0, min(L[i], L[j] - delta)):
                slack = t[j] - t[i] + rate[j] * (n + delta) - rate[i] * n - d[i][j]
                if delta == D[i][j]:
                    assert slack >= 0, (i, j, delta, n, slack)
                else:
                    assert slack < 0 or limit and slack == 0, (i, j, delta, n, slack)


def read():
    D, L = panel()
    assert D[0][4] == 3728 and D[0][5] == 3727 and D[4][5] == 1
    assert L[0] - D[0][4] == N and L[5] == M and L[4] == M + 1
    for sign in (-1, 1):
        audit(D, L, witness(D, sign), True)
        audit(D, L, witness(D, sign, F(999999, 1000000)))
    return dict(
        panel_sha256=PIN,
        intervals=L,
        thresholds=D,
        B_to_C_first_last=[0, N],
        B_affine_drift_open=[str(LOW), str(HIGH)],
        last_triangle_starts=[M - 1, M],
        held_routes=[[5, j, 0] for j in (1, 2, 3)],
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
