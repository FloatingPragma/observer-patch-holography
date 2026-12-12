"""Predict from address data alone, then test the measured work ratios."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import asin, ceil, exp, floor, log, pi, sqrt
from pathlib import Path

from .bound import budget, finite, root

HERE = Path(__file__).parent
S = (0.5, 1.015, 1.029, 1.15, 1.5)
D = (2000, 4000, 8000)
GRID = (1 / 16, 1 / 32)
UNIT = 10**12
ERROR = F(1, 10**7)
assert F(3, 23) ** 8 + F(2, UNIT) < ERROR


def outward(x, y):
    return [floor(10**7 * x) / 1e7, ceil(10**7 * y) / 1e7]


def predict(left, odd, plus, minus):
    """Finite brackets from three readings and a branch bit. No rate or work."""
    assert all(0 <= q <= UNIT for q in (left, odd, plus, minus))
    z = abs(1 - 2 * F(left, UNIT))
    parity = F(odd, UNIT)
    assert 0 <= z and z + ERROR < F(1, 2)
    assert F(3, 4) + ERROR < parity <= 1
    s_lo, s_hi = max(F(0), z - ERROR), z + ERROR

    def radius(x, side):
        return root((1 + root(1 - 4 * x * x)[side]) / 8)[side]

    r0, r1 = radius(s_hi, 0), min(F(1, 2), radius(s_lo, 1))
    raw = sqrt(1 - z * z) / 2
    # Actual speed on the unmodified contact, from the difference
    # of the oppositely prepared currents over 1/128 action.
    speed = 64 * F(plus - minus, UNIT)
    err = F(1, 10**9)
    correction = F(6, 5) ** 2 / F(6 * 128**2)
    low, high = speed - err, (speed + err) / (1 - correction)
    assert 0 < low < high
    return dict(
        pooled_radius=round(raw, 9),
        line_radius=outward(r0, r1),
        speed=outward(low, high),
        onset=outward(low / r1, high / r0),
    )


def forecast(data):
    assert data["probability_unit"] == UNIT and data["slots"] == [0, 1]
    assert data["clock_unit"] == 10**24
    assert data["plan_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    assert (
        data["manifest_sha256"]
        == sha256(
            (HERE.parents[2] / "runs/level202-r7904/manifest.json").read_bytes()
        ).hexdigest()
    )
    w = [1]
    for _ in range(8):
        w = [sum(w[max(i - 15, 0) : i + 1]) for i in range(len(w) + 15)]
    assert w == data["wait_weights"]
    for count, t in zip(data["neutral_bright"], (1, pi / 2, 1 / 128), strict=True):
        assert abs(2 * asin(sqrt(count / data["clock_unit"])) - t) < 1e-12
    rows = {}
    observed = []
    for i, a, left, odd, plus, minus, switch in data["trials"]:
        assert (i, a) not in rows
        rows[i, a] = predict(left, odd, plus, minus)
        observed.append((i, a, switch))
    assert set(rows) == set(product(range(141), (1, 0.5)))
    # Separate displacements never set or sharpen a forecast.
    for i, a, switch in observed:
        r0, r1 = rows[i, a]["line_radius"]
        square = switch / (2 * UNIT)
        assert r0**2 - ERROR < square < r1**2 + ERROR
        rows[i, a]["displacement_radius"] = round(sqrt(square), 9)
    return rows


def decode(positions, work):
    predictions = forecast(positions)
    assert work["work_unit"] == 10**13
    error = budget(positions["wait_weights"])
    controls = dict(positions["controls"])
    assert controls["original"] == 0 and set(controls) == {"original", "matched", "low"}
    counters = set()
    for grid, table in work["pulse_counters"]:
        for s, d, last, earlier, total in table:
            assert total > last + earlier
            u, v = [
                2 * asin(sqrt(c / positions["clock_unit"])) for c in (last, earlier)
            ]
            assert abs(log(u / v) - s) < 1e-8 and (grid, s, d) not in counters
            assert abs(u * d / grid - exp(-s * grid / 2)) < 1e-8
            counters.add((grid, s, d))
    assert counters == set(product(GRID, (0, *S), D))
    todo = set(product(controls, (1, 0.5)))
    result = []
    errs = {h: 0 for h in GRID}
    held_wrong = []
    for bank in work["banks"]:
        name, a = bank["name"], bank["rate"]
        todo.remove((name, a))
        p = predictions[controls[name], a]
        low, high = p["onset"]
        gains = {}
        for h, s, d, mobile, total in bank["comparisons"]:
            assert (h, s, d) not in gains
            assert abs(9 * d * (total - mobile) / work["work_unit"] - 1) < 1e-8
            gains[h, s, d] = 9 * d * (total - bank["blank"]) / work["work_unit"] - 1
        assert set(gains) == counters

        def extrapolate(h, s):
            x, y, z = [gains[h, s, d] for d in D]
            return (x - 6 * y + 8 * z) / 3

        outcomes = []
        for h in GRID:
            direct = extrapolate(h, 0)
            assert direct > 0.1
            for s in S:
                actual = extrapolate(h, s) / direct
                expected = [1 / (1 + (s / f) ** 2) for f in (low, high)]
                lo, hi = finite(h, s, low, high, error)
                assert lo < actual < hi
                assert (s < low and lo > F(1, 2)) or (s > high and hi < F(1, 2))
                errs[h] = max(errs[h], max(abs(v - actual) for v in expected))
                assert (s < low and actual > 0.5) or (s > high and actual < 0.5)
                if h == min(GRID):
                    outcomes.append([s, *outward(lo, hi), round(actual, 8)])
                    # The pooled width on the same copies is a competing
                    # claim for the radius. It must fail on a held reading.
                    slow, fast = [v / p["pooled_radius"] for v in p["speed"]]
                    if (s < slow and actual < 0.5) or (s > fast and actual > 0.5):
                        held_wrong.append([name, a, s])
        result.append(
            dict(
                source=name,
                rate=a,
                **p,
                static_excess=round(extrapolate(min(GRID), 0), 8),
                s_finite_interval_and_reading=outcomes,
            )
        )
    assert not todo
    assert ["original", 1, 1.029] in held_wrong and ["low", 1, 1.15] in held_wrong
    assert errs[min(GRID)] < 0.00005 and errs[max(GRID)] < 0.00016
    return dict(
        position_banks=len(predictions),
        coarse_max_error=round(errs[max(GRID)], 9),
        fine_max_error=round(errs[min(GRID)], 9),
        pooled_onset_rejected=held_wrong,
        results=result,
    )


def records():
    p = HERE / "positions.json"
    work = json.loads((HERE / "work.json").read_bytes())
    assert work["positions_sha256"] == sha256(p.read_bytes()).hexdigest()
    return json.loads(p.read_bytes()), work


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(decode(*records()), indent=2))
