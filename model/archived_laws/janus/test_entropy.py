"""Check all archived masses, then execute a selection of complete sphere replays."""

from itertools import product
import json
from math import log, sqrt

from . import law
from .entropy import check


def test_measured_balances_and_controls():
    results = check.portable(check.analyze())
    saved = json.loads((law.RECORDS / "entropy/results.json").read_text())
    assert results == saved and saved["complete_runs"] == 8640
    for run in saved["seals"]:
        assert run["slots"] == [10, 8]
        middle = 12 if run["n"] == 20 else 40
        outside = (run["n"] - middle) // 2
        assert run["hist"] == {"8": outside, "9": middle, "10": outside}
    pair = saved["pairs"]
    assert pair["equal_only"]["H_slope"] > 0 > pair["subset_parity"]["H_slope"]
    triple = saved["triples"]
    assert abs(triple["projections"]["A"]["H_slope"] - log(2) / sqrt(5)) < 1e-11
    assert abs(triple["no_count_entropy_slope"] - 2 * log((1 + sqrt(5)) / 2)) < 1e-11


def test_replay_public_words_in_other_schedules():
    for arm, (u, v, z), order in product(
        check.ARMS, [(0, 0, 0), (1, 3, 11), (11, 11, 11)], (0, 1)
    ):
        start = list(law.opening(20, 321))
        for h, slots in enumerate([((1, u),), ((1, v), (0, z))]):
            start[h] = (int(arm[h]), slots + start[h][1][len(slots) :])
        _, books, _, clocks = law.run(0, tuple(start), order=order)
        assert clocks[1][3] == 4 and clocks[19][-1] == 9
        seal = books[1][0][1]
        pages = seal[1][2] + seal[0][:2]
        final = books[19][-1]
        assert pages == final[0][0][:1] + final[1][0][:2]
        s = "".join("+-"[sign < 0] for p in pages for sign in (p.x, p.y, p.w))
        archive = json.loads((law.RECORDS / "entropy" / f"{arm}.json").read_text())
        assert s == archive["words"][144 * u + 12 * v + z]


def test_full_observer_signal_and_external_control():
    from .entropy import gravity

    result = json.loads((law.RECORDS / "entropy/gravity.json").read_text())
    contrasts = gravity.contrast()
    assert contrasts == result["janus"]
    for key in ("A", "B", "BC"):
        assert contrasts[key]["entropy_slope"] == 0
    for key in ("AB", "ABC"):
        assert abs(contrasts[key]["entropy_slope"] - log(3) / 2) < 1e-11
    for key, x in gravity.comparison().items():
        assert abs(x - result["external"][key]) < 1e-12 * abs(x)
    assert -95 < result["external"]["relative_difference_ppm"] < -94
