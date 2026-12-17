import json
from math import log

from .balance import HERE, evaluate


def test_all_visible_contacts():
    out = evaluate()
    assert out == json.loads((HERE / "response.json").read_text())
    assert out["gate"] == {"eligible": 18, "unavailable": 31}
    assert out["per_link"][11] == [6656, 768, 768]
    assert out["context_counts"] == {"4": 14, "3": 43, "2": 41}
    assert out["transferred_coefficient_failures"] == 84
    for profile in out["slope_table"].values():
        for _, _, d, a, b, c, h, k in profile:
            assert c == b == a * (d - 1) and k > 0
            assert abs(h + log(b / (a + b))) < 1e-13


def test_unbalanced_and_moving_reference():
    for d in (2, 3, 4):
        tied = 2 * (d - 1)
        quiet = 1
        stay = tied * 0.75
        change = tied * 0.25
        h = log((stay + quiet) / change)
        a = -log(stay / (stay + quiet))
        assert abs(h - a - log(3)) < 1e-14
        p = (d - 1) / (2 * d - 1)

        def total(q):
            return -q * log(q) - (1 - q) * log(1 - q) - (1 - q) * log(q / (1 - q))

        e = 1e-5
        assert abs((total(p + e) - total(p - e)) / (2 * e) + 1 / p) < 1e-7
