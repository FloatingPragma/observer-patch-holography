"""Accept, then release. Test local holding time against path-dependent waiting."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
import json
from math import isqrt
from pathlib import Path

from . import shell_ray as shell
from ..slice202 import ranges_relax as rel, ranges_space as alt

OUT = Path(__file__).with_suffix(".json")
EARLY = "fc8b50df3496c37825cf97ff4a01af1910b3ab40ef833b09786662d24ebcffc1"
PANEL = shell.s.c.PANEL
EPS = F(".003")


def load():
    root = OUT.parent.parent

    def data(name, pin):
        blob = (root / name).read_bytes()
        assert sha256(blob).hexdigest() == pin
        return json.loads(blob)

    panel = data("slice202/ranges.json", PANEL)
    old = data("slice202/ranges_limit.json", EARLY)
    later = data("row_28/expansion.json", shell.HOME)
    assert old["panel_sha256"] == later["panel_sha256"] == PANEL
    assert later["manifest_sha256"] == shell.s.c.PIN
    points = later["control"]["supplied_coordinates_milli"]
    assert points[:7] == list(map(list, rel.SPACE[:7]))
    return (
        panel,
        old["receipts"] + later["receipts"],
        points[:7] + list(map(list, rel.SPACE[7:])) + points[7:],
    )


def stationary(panel, rows):
    r, s = [x["arrivals"] for x in rows]
    n = s[0]
    d = panel["direct_records"]
    h = panel["productive_ticks"]
    D = d[0][4]
    assert r[2] == n + 2 and r[3] == n and s[1] == n - 1 and s[3] == n + 1
    assert d[1][4] == D - 1 and n + D - 1 <= h[4]
    assert all(d[i][0] == d[0][i] == 1 and h[i] >= n + 2 for i in (1, 2, 3))
    stop = h[0] - 1
    assert stop <= h[1]
    # Bound the two angular errors from the geodesic inequality, including waits.
    lam = F(".892")
    for row, b, e in ((r, 1, F(".098")), (s, lam, F(".452"))):
        a, B = row[0], row[4]
        assert 0 <= B - 1 - D < h[0] and B <= h[4]
        assert (a - 1 - 2 - 12 - 2 * EPS) / 2 - 1 > 1460
        m = D + a - B + 3 + EPS
        lower = 1 - m * (F(1, 3700) + F(1, 1460))
        assert lower > lam and m / 3700 < lower**2
        assert 1 + b * b - 2 * b * lower < e * e
    assert 1 - lam < F(".452")
    base = lam * F(".098") + 2 * F(".452")
    ceiling = base + (1 + 2 * lam) * EPS + lam * F(2, stop - 1)
    assert ceiling < 1
    drop = (1 - base) / lam
    assert drop > F(".0096")
    return dict(
        n=n,
        miss_at_N2=r[2] - 1,
        required_one_lt=str(ceiling),
        path_wait_gt=str(EPS),
        zero_path_drop_gt=str(drop),
    )


def delay(i, j, points, gate=True):
    diff = [x - y for x, y in zip(points[i], points[j], strict=True)]
    length2 = sum(v * v for v in diff)
    added = 0
    if gate and j == 3:
        axis = [x - y for x, y in zip(points[4], points[3], strict=True)]
        dot = sum(x * y for x, y in zip(diff, axis, strict=True))
        q = length2 * sum(x * x for x in axis)
        added = int(dot < 0 and 4 * dot * dot > q and 10000 * dot * dot < 9801 * q)
    return isqrt(length2 - 1) // 1000 + 1 + added


def transfer(panel, rows, points):
    D = panel["direct_records"]
    assert all(delay(i, j, points) == D[i][j] for i, j in permutations(range(7), 2))
    readings = []
    for i, row in enumerate(rows, 7):
        direct = [delay(i, j, points, False) for j in range(7)]
        gated = [delay(i, j, points) for j in range(7)]
        # A replay forwarded only at a receiving commit cannot shortcut the gate.
        assert all(gated[a] + D[a][b] >= gated[b] for a, b in permutations(range(7), 2))
        assert gated == row["arrivals"]
        readings.append(dict(origin=row["origin"], direct=direct, gated=gated))
    return readings


def prediction(points, a, b):
    # Use C and A only. Distances from the two stations are r and s.
    assert points[0] == [0, 0, 0] and all(points[i][1:] == [0, 0] for i in (2, 4, 5, 6))
    d = F(points[4][0], 1000)
    step = F(points[2][0], 1000)
    assert step == d - F(points[5][0], 1000) == F(points[6][0], 1000) - d
    diff, low = a - b - 1, F(b - 1, 2)
    assert 0 < diff < d and low > step
    cos = (2 * low * diff + diff**2 - d * d) / (2 * low * d)
    assert cos > F(".129")
    # The K leg is shorter too, since 2*(x-d) > step.
    assert 2 * low * cos > step
    assert step * cos > F(".128")
    # At C, x/r > diff/d. Square the desired shorter N2 distance.
    margin = F(".504")
    assert 2 * low * (step * diff / d - margin) > step**2 - margin**2
    return {
        "N2_at_most": a,
        "H_at_least": b,
        "K_at_most": b,
        "N2_shorter_than_C_gt": str(margin),
        "H_longer_than_A_gt": str(F(".128")),
    }


def run():
    panel, rows, points = load()
    proof = stationary(panel, rows[2:])
    calibration = transfer(panel, rows, points)
    X = panel["extra_home"]
    a, b = X["arrivals"][0], X["arrivals"][4]
    pred = prediction(points, a, b)
    n, h, k = [X["arrivals"][j] for j in (2, 5, 6)]
    assert n > pred["N2_at_most"] and h < pred["H_at_least"] and k > pred["K_at_most"]
    alt.check(panel)
    return dict(
        manifest_sha256=shell.s.c.PIN,
        panel_sha256=PANEL,
        first_pair_sha256=EARLY,
        second_pair_sha256=shell.HOME,
        receivers=panel["offsets"],
        stationary=proof,
        calibration=calibration,
        fifth=dict(
            origin=X["origin"], CA=[a, b], prediction=pred, actual_N2_H_K=[n, h, k]
        ),
        measured_bearing=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
