"""Independent impulse geometry, controls and endpoint inequalities."""

from fractions import Fraction as F
from itertools import product
import json
from math import ceil, dist, sqrt

from . import service_time as s


def test_records():
    assert json.loads(s.OUT.read_bytes()) == s.run()
    _, rows, _ = s.load()
    assert rows[2]["arrivals"] == [2939, 2938, 2940, 2938, 6665, 6664, 6666]
    assert rows[3]["arrivals"] == [2938, 2937, 2939, 2939, 6556, 6555, 6557]


def test_wait_budget():
    # Check all corners before bounding the clock terms, with outward rounding.
    lam = F(".892")
    e = F(".003")
    for p, q in product([0, 1], repeat=2):
        bound = (1 - lam) * (2 - p - q) + lam * F(".098") * q + F(".452") * (p + q)
        assert bound + (1 + 2 * lam) * e + lam * F(2, 13950) < F(".9999")
        assert bound + lam * F(".0096") < 1


def test_angle_gate():
    panel, rows, pts = s.load()

    def cosine(i):
        # Cosine law, rather than projecting on either survey direction.
        a, b, c = dist(pts[3], pts[i]), dist(pts[3], pts[4]), dist(pts[4], pts[i])
        return (a * a + b * b - c * c) / (2 * a * b)

    for i in range(len(pts)):
        if i == 3:
            continue
        z = cosine(i)
        delay = int(-0.99 < z < -0.5)
        assert delay == int(i in (8, 10))
        assert min(abs(z + 0.99), abs(z + 0.5)) > 0.005
        observed = (
            panel["direct_records"][i][3] if i < 7 else rows[i - 7]["arrivals"][3]
        )
        assert ceil(dist(pts[i], pts[3]) / 1000) + delay == observed
    # A continuously forwarding N1 would beat the proposed gate.
    for i in (8, 10):
        fast = (dist(pts[i], pts[1]) + dist(pts[1], pts[3])) / 1000
        assert ceil(fast) < rows[i - 7]["arrivals"][3]


def test_fifth():
    panel, _, pts = s.load()
    target = panel["extra_home"]["arrivals"]
    # Explicit fifth origin admitting both calibration hits with epoch zero.
    r, h = target[0] - 0.5, target[4] - 0.5
    d = pts[4][0] / 1000
    x = (r * r + d * d - h * h) / (2 * d)
    station = (1000 * x, 1000 * sqrt(r * r - x * x), 0)
    times = [ceil(dist(station, pts[i]) / 1000) for i in (0, 4, 2, 5, 6)]
    assert times[:2] == [9279, 7395]
    assert times[2] <= 9279 and times[3] >= 7395 and times[4] <= 7395
    assert [target[i] for i in (2, 5, 6)] == [9280, 7394, 7396]
    other = s.alt
    assert [
        ceil(dist(other.HOME, y) / 1000) + other.EMISSION for y in other.SPACE
    ] == target
