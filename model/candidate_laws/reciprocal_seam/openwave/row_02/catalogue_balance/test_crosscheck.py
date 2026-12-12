"""Independent record checks, including a two-listener inversion in exact fractions."""

import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "crosscheck.json").read_bytes())


def test_later_exchange():
    rows = json.loads(
        (HERE.parents[1] / "row_09/quiet_witness/decisions.json").read_bytes()
    )
    assert rows["manifest_sha256"] == DATA["manifest_sha256"]
    appointments = {(k, j): (a, b, neutral) for k, j, a, b, neutral, *_ in rows["rows"]}
    assert (
        len({x[:2] for x in appointments.values()}) == DATA["counts"]["contacts"] == 481
    )
    assert len({r["id"] for r in DATA["cases"]}) == len(DATA["cases"]) == 11
    for r in DATA["cases"]:
        a, _, _, b, _, _ = r["birth"]
        k, j = r["key"].split("/")
        assert appointments[k, int(j)] == (*sorted((a, b)), r["neutral"])
        assert r["gate"][0] == a and r["gate"][3] not in (a, b)
        predicted = 3 if r["neutral"] == b else 0
        assert r["predict"] == predicted and r["read"] == [predicted, -predicted]
        assert r["reset"] == [0, 0]
        assert r["simulation"]["accepted"] == ("sent" if predicted else "neutral")
    assert sum(r["predict"] == 3 for r in DATA["cases"]) == 4
    assert sum(r["simulation"]["choices"] for r in DATA["cases"]) == 792
    assert sum(r["simulation"]["unrestricted"] for r in DATA["cases"]) == 6


def test_two_receivers():
    (row,) = [r for r in DATA["cases"] if "example" in r]
    (i, x, y1), (j, z, y8) = row["example"]
    assert (i, j) == (1, 8)
    assert len(set(x[::3] + z[::3] + row["birth"][::3] + [row["gate"][3]])) == 7
    seen = set()
    for u, v in product((0, 3), repeat=2):
        first = F(-21 * u - 20 * v, 180)
        second = F(-u + 20 * v, 180)
        assert (
            -90 * (first + second) / 11 == u and (-9 * first + 189 * second) / 22 == v
        )
        seen.add((first, second))
        if u == v == 3:
            assert (F(y1), F(y8)) == (first, second)
    assert len(seen) == 4
