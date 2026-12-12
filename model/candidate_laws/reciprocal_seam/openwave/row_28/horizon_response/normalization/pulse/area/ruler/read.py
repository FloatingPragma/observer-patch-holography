"""Can the first rejected pair pay for the area at the last accepted station?"""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import acos, ceil, floor, pi, sqrt
from pathlib import Path

from mpmath import iv
import numpy as np

from ...turn import read as turn

HERE = Path(__file__).resolve().parent


def words(m):
    """Five attempts. No loss is discarded. Separate copies check the turns."""
    h = pi / 2 if m == 4 else 2 * acos(m ** (-0.25))
    start = turn.pulse.step.rec.START
    g = start @ (sqrt(2) * start.conj().T)
    turn.near(g, turn.HOME)
    axes = np.linalg.eigh(turn.X)[1][:, ::-1]
    for n in turn.VALS + (4,):
        mark = turn.triangle(n, h)
        np.testing.assert_allclose(
            mark["x"],
            np.sign(n) * (m ** abs(n) - 1) / (m ** abs(n) + 1),
            rtol=0,
            atol=6e-13,
        )
    out = []
    for n in range(5):
        x = Q(m**n - 1, m**n + 1)
        p = Q(m - 1, 2 * m ** (n + 1))
        turn.near(
            turn.ball.marginal(g) / turn.weight(g), (turn.UNIT + float(x) * turn.X) / 2
        )
        v, first = turn.pulse.step.rec.visit(g @ axes, h)
        v, second = turn.pulse.step.rec.visit(v, 2 * pi - h)
        g = turn.follow(g, axes, h)
        turn.near(g, v @ axes.conj().T)
        # Loss on either visit has the same home sign. Their relative
        # frequencies do not depend on how many earlier pairs were kept.
        turn.near(turn.weight(first) + turn.weight(second), float(p))
        turn.near(turn.weight(second) / turn.weight(first), 1 / sqrt(m))
        for loss in (first, second):
            turn.near(
                turn.ball.marginal(loss) / turn.weight(loss), (turn.UNIT - turn.X) / 2
            )
        out.append((x, p))
    survivors = Q(m**5 + 1, 2 * m**5)
    turn.near(turn.weight(g), float(survivors))
    assert sum(p for _, p in out) + survivors == 1
    return out, survivors


def interval(q):
    return iv.mpf(q.numerator) / q.denominator


def coordinates(words, errors):
    rows = []
    for x, p in words:
        y = interval(x)
        z = interval(p)
        if errors:
            y += iv.mpf(["-0.0001", "0.0001"])
            z *= iv.mpf(["0.99", "1.01"])
        r = iv.sqrt(1 - y * y)
        volume = (iv.atan2(y, r) - y * r) / 2
        rows.append((volume, y * y, iv.log(z)))
    return rows


def solve(triple):
    (u, a, p), (v, b, q), (w, c, r) = triple
    t = (v - u) / (w - u)
    assert 0 < t and t < 1
    da = b - a - t * (c - a)
    dl = q - p - t * (r - p)
    assert 0 < da
    return da, dl, dl / da


def bounds(x):
    n = 10**8
    lo = floor(float(x.a) * n) - 1
    hi = ceil(float(x.b) * n) + 1
    assert iv.mpf(lo) / n < x and x < iv.mpf(hi) / n
    return [lo / n, hi / n]


def run(m):
    entries, kept = words(m)
    exact = coordinates(entries[1:], False)
    noisy = coordinates(entries[1:], True)
    # The area scale is used for the size of a missing term only.
    target = 5 * 4**202 * iv.mpf("1.6309682414")
    tests = []
    for i in range(2):
        a, b, s = solve(exact[i : i + 3])
        f, g, k = solve(noisy[i : i + 3])
        tests.append(
            dict(
                stops=[i + 1, i + 2, i + 3],
                area_contrast=bounds(a),
                log_weight_contrast=bounds(b),
                inferred_horizon_nats=bounds(s),
                with_error=bounds(k),
                missing_contrast_at_nominal_scale_with_error_in_1e121_nats=bounds(
                    (target * f - g) / iv.mpf("1e121")
                ),
            )
        )
    return dict(
        cos_fourth_power=f"1/{m}",
        last_kept_x_then_failure_probability=[[str(x), str(p)] for x, p in entries],
        through_five=str(kept),
        tests=tests,
    )


def read():
    src = turn.pulse.HERE / "record.json"
    parent = json.loads(src.read_bytes())
    assert parent == turn.pulse.read()
    old = iv.dps
    try:
        iv.dps = 45
        return {k: parent[k] for k in ("release", "manifests", "sites")} | dict(
            pulse_sha256=sha256(src.read_bytes()).hexdigest(),
            radius_fraction_error="0.0001",
            relative_probability_error="0.01",
            half_exchange=run(4),
            half_radius=run(3),
        )
    finally:
        iv.dps = old


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
