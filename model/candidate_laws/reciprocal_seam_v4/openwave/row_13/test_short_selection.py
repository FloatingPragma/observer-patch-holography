"""Replay and check the all-time bounds directly from signed frequencies."""

from fractions import Fraction as Q
import json
import numpy as np
from . import short_selection as s

DATA = json.loads(s.OUT.read_bytes())
SCALE = DATA["unit"]
EPS = Q(1, 20000)


def test_replay():
    actual = s.read()
    for key in actual:
        if key not in ("N", "P"):
            assert actual[key] == DATA[key]
            continue
        new, old = actual[key], DATA[key]
        assert new["calibration_sha256"] == old["calibration_sha256"]
        np.testing.assert_allclose(new["odd_copy"], old["odd_copy"], atol=3, rtol=0)
        for table in ("endpoints", "visits"):
            for a, b in zip(new[table], old[table], strict=True):
                for k in a:
                    np.testing.assert_allclose(a[k], b[k], atol=3, rtol=0)


def test_duration_and_controls():
    for side, limit in [("N", "2.146"), ("P", "2.041")]:
        row = DATA[side]
        for i in range(2):
            assert row["endpoints"][0]["tags_no_cut"][i] > SCALE // 4
            for first in (0, 4):
                value = 0
                for visit in row["visits"][first : first + 4]:
                    value += (Q(visit["square"][i], SCALE) + EPS) / 108
                    value += Q("1.570797") * sum(
                        Q(rate[i], SCALE) + EPS for rate in visit["odd"]
                    )
                assert value < (Q(limit) if i == 0 else Q("2.364"))
        assert [r[1] for r in row["odd_copy"]] == [SCALE // 2] * 2


def test_all_stops():
    registered = json.loads(s.OUT.with_name("singlet_cuts.json").read_bytes())
    for side, j, rates in [
        ("N", 1, [1960, 6420, 410, 1240]),
        ("P", 0, [1930, 6110, 78, 382]),
    ]:
        row = DATA[side]
        p = 1 - 2 * (Q(row["odd_copy"][j][0], SCALE) + EPS)
        for i, r in enumerate(row["endpoints"][:4]):
            ref = registered[side]["stops"][i]
            assert abs(r["no_cut"][j + 2] + ref["split"][j] - SCALE) < 10
            assert abs(r["no_gap"][j + 2] + ref["gap"][j] - SCALE) < 10
            assert abs(r["tags_no_cut"][j + 2] - ref["full_tag"][j]) < 10
            assert abs(r["tags_no_gap"][j + 2] - ref["gap_safe_tag"][j]) < 10
            for key, rate in zip(
                ("no_cut", "no_gap", "tags_no_cut", "tags_no_gap"), rates, strict=True
            ):
                q = Q(r[key][j + 2], SCALE) - EPS
                assert p + q > 1
                a, b = p * q, (1 - p) * (1 - q)
                d = a + b - Q(rate, 10000)
                assert d > 0 and d * d > 4 * a * b
