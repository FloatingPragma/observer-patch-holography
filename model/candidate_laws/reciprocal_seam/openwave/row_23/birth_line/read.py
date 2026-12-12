"""Recover the bright line, then compare the full gains with its predictions."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import acos, asin, cos, exp, log, pi, sin, sqrt
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = (1 / 16, 1 / 32)
SPEEDS = (0.5, 1.004, 1.015, 1.08, 1.5)


def verify(data):
    assert data["plan_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    for name, key in (
        ("row_30/collective-wiring.json", "wiring_sha256"),
        ("../runs/level202-r7904/manifest.json", "manifest_sha256"),
    ):
        assert sha256((HERE.parents[1] / name).read_bytes()).hexdigest() == data[key]
    cases = {x["name"]: x for x in data["cases"]}
    assert set(cases) == {"matched", "low", "original"}
    # Reconstruct all neutral additions from the source link's response
    # to an extra unit at each of the seven spare holders.
    j = dict(zip(data["sites"], map(F, data["transfer"]), strict=True))
    original = cases["original"]
    origin = F(original["pre"])
    slots = [
        p
        for p, tag in zip(j, original["labels"], strict=True)
        if not tag and p not in (1557806148, 1557806150, 1557806192)
    ]
    search = sorted(
        (origin - 3 * j[p] + sum(j[i] for i in colours), p, *colours)
        for p in slots
        for colours in combinations([v for v in slots if v != p], 3)
    )
    assert len(search) == 140
    assert [[str(f), *seats] for f, *seats in search] == data[
        "preflux_lower_and_three_colours"
    ]
    assert sum(r[0] == F(3, 2) for r in search) == 1
    assert F(cases["low"]["pre"]) == search[0][0]
    assert F(cases["matched"]["pre"]) == F(3, 2)
    for case in cases.values():
        assert case["strict"] == [
            [4 + x, [coin, -2], str(F((-1) ** x, 2))]
            for coin, x in product(range(2), repeat=2)
        ]
        assert case["quiet"] == [[0, None, "1"]]
        for rows in (case["costs"], case["blank_costs"]):
            for e, _, price, _, direct in rows:
                assert F(price) * 18 == 1 - 2 * F(e) and F(direct) - F(price) == F(1, 9)
        a, b = [list(map(F, row)) for row in case["costs"]]
        assert a[0] == F(case["pre"]) and a[0] - b[0] == 3
        assert a[1] - b[1] == (a[0] - F(3, 2)) / 3
        assert a[3] - b[3] == a[1] - b[1] - F(1, 3)
    return cases


def decode(data):
    cases = verify(data)
    work, clock = data["work_divisions"], data["clock_divisions"]
    assert work == 10**13 and clock == 10**20

    def duration(n):
        return 2 * asin(sqrt(n / clock))

    widths = {}
    for step, s, d, counts in data["clocks"]:
        assert len(counts) * step == 32 and (step, s, d) not in widths
        w = list(map(duration, counts[::-1]))
        assert abs(log(w[0] / w[round(1 / step)]) - s) < 1e-7
        assert all(
            abs(x - step * exp(-s * (i + 0.5) * step) / d) < 2e-10
            for i, x in enumerate(w)
        )
        widths[step, s, d] = w
    assert set(widths) == set(product(STEPS, SPEEDS, (2000, 4000)))
    readings, errors = (
        [],
        dict(pulse=0, continuous=0, finer_continuous=0, half_margin=1),
    )
    expected = set(product(cases, (1, 0.5)))
    for bank in data["banks"]:
        name, rate = bank["case"], bank["rate"]
        expected.remove((name, rate))
        detuning = rate * (float(F(cases[name]["pre"])) - 1.5) / 3
        t1, t2, _ = bank["switch"]
        # No driven work is used to infer the line.
        gap = acos(t2 / (2 * t1) - 1)
        assert abs(gap**2 - 1 - detuning**2) < 2e-11
        assert abs(2 * duration(bank["half_wait_twice"]) - pi / gap) < 1e-11
        for t, (count, sw, left) in enumerate(
            zip(
                bank["calibration_hits"],
                bank["switch"],
                bank["lower_on_left"],
                strict=True,
            ),
            1,
        ):
            assert abs(duration(count) - t) < 1e-12
            p = (1 - cos(gap * t)) / (2 * gap**2)
            assert (
                abs(p - sw / work) < 1e-11
                and abs(0.5 - detuning * p - left / work) < 1e-11
            )
        # Static induced part, normalized to the direct change measured by B.
        static = rate / (2 * gap**4)
        gains = {}
        for step, s, d, off, on in bank["mobile_and_total"]:
            assert (step, s, d) not in gains
            assert all(
                abs(9 * d * (x - y) / work - 1) < 5e-9
                for x, y in zip(on, off, strict=True)
            )
            arms = [
                9 * d * (z - y) / work for z, y in zip(on, bank["blank"], strict=True)
            ]
            predicted = 1 + rate * d / (2 * gap**3) * sum(
                x * sin((i + 0.5) * step * gap)
                for i, x in enumerate(widths[step, s, d])
            )
            gains[step, s, d] = [*arms, predicted]
        assert gains.keys() == widths.keys()
        out = []
        for step, s in product(STEPS, SPEEDS):
            a, b, linear = [
                2 * x - y
                for x, y in zip(gains[step, s, 4000], gains[step, s, 2000], strict=True)
            ]
            gain = (a + b) / 2
            fraction = (gain - 1) / static
            exact = 1 + static * gap**2 / (gap**2 + s**2)
            assert (fraction > 0.5) == (s < gap)
            errors["half_margin"] = min(errors["half_margin"], abs(fraction - 0.5))
            errors["pulse"] = max(errors["pulse"], abs(gain - linear))
            errors["continuous"] = max(errors["continuous"], abs(gain - exact))
            if name == "matched":
                assert abs(a - b) < 1e-7
            if step == min(STEPS):
                errors["finer_continuous"] = max(
                    errors["finer_continuous"], abs(gain - exact)
                )
                out.append([s, *[round(x, 8) for x in (a, b, gain, exact, fraction)]])
        readings.append(
            dict(
                case=name,
                rate=rate,
                gap=round(gap, 10),
                static_excess=round(static, 9),
                finer=out,
            )
        )
    assert not expected
    assert errors["pulse"] < 5e-7 and errors["continuous"] < 2e-4
    assert errors["finer_continuous"] < 4e-5 and errors["half_margin"] > 0.001
    return dict(
        finer_columns=[
            "inverse rise",
            "no wait",
            "half wait",
            "mean",
            "predicted continuous",
            "retained fraction",
        ],
        results=readings,
        checks={k: round(x, 10) for k, x in errors.items()},
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(
        json.dumps(decode(json.loads((HERE / "records.json").read_bytes())), indent=2)
    )
