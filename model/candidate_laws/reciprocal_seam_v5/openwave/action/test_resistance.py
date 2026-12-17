"""Independent terminal checks for the charged arrival resistance."""

import json
from itertools import pairwise
from math import pi

import pytest

from . import resistance as r

G, CHI = pi / 4, 1 / 108


def test_inverse_and_held_global_shift():
    data = r.report()
    pinned = json.loads(r.FILE.read_bytes())
    assert data["manifest"] == pinned["manifest"]
    for name, case in data["paths"].items():
        stored = pinned["paths"][name]
        assert case["homes"] == stored["homes"]
        assert case["ranks"] == stored["ranks"]
        for key in ("neutral", "held_plus_two", "forecast"):
            assert case[key] == pytest.approx(stored[key], abs=1e-13, rel=0)
        assert case["held_plus_two"] == pytest.approx(
            case["forecast"], abs=1e-12, rel=0
        )
        assert case["neutral"] == pytest.approx(
            [0.5 / j for j in range(1, len(case["ranks"]))], abs=1e-13
        )
        for j, (a, b) in enumerate(
            zip(
                case["negative_zero_positive"],
                stored["negative_zero_positive"],
                strict=True,
            )
        ):
            assert a == pytest.approx(b, abs=1e-13, rel=0)
            assert min(a) > 0.06
            assert a == pytest.approx(
                r.predict(G, CHI, -4, [e + j - 1 for e in case["fields"]]), abs=1e-13
            )
        for i, pair in enumerate(case["inferred"]):
            assert pair == pytest.approx([CHI, case["fields"][i]], abs=1e-10, rel=0)
            assert pair == pytest.approx(stored["inferred"][i], abs=1e-10, rel=0)
        for key, series in case["r_times_hit"].items():
            assert series == pytest.approx(stored["r_times_hit"][key], abs=1e-13, rel=0)
            assert (
                all(a > b for a, b in pairwise(series))
                if key != "defect"
                else all(a < b for a, b in pairwise(series[1:]))
            )
        assert case["r_times_hit"]["defect"][1] < 0.489
        assert case["r_times_hit"]["uniform_plus_three"][-1] < 0.485
        assert case["r_times_hit"]["uniform_minus_three"][-1] > 0.499


def test_signed_alias_and_vacancies():
    for _, ranks in r.survey.sources().values():
        for tag, bg in ((5, 0), (1, 0), (1, 5), (5, 1)):
            q = r.law.Q[tag] - r.law.Q[bg]
            fields = [(-1) ** j * j for j in range(len(ranks))]

            def layers(f, ranks=ranks, tag=tag, bg=bg):
                return r.visits(ranks, f, tag, bg)

            a = layers(fields)
            b = layers([q - e for e in fields])
            for (_, x), (_, y) in zip(a, b, strict=True):
                assert x == pytest.approx(y, abs=1e-13, rel=0)
            hit = r.observed(a)
            assert hit == pytest.approx(r.predict(G, CHI, q, fields), abs=1e-13, rel=0)
            assert hit == pytest.approx(
                r.observed(layers(fields[:-1] + [42])), abs=1e-13, rel=0
            )
            assert (
                abs(
                    r.observed(layers([e + 1 for e in fields]))[1]
                    - r.observed(layers([q - e + 1 for e in fields]))[1]
                )
                > 1e-6
            )
