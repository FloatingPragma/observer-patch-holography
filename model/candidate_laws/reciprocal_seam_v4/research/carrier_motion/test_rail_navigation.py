"""Remove the chart, move the clock origins, and challenge the reserved comparisons."""

from copy import deepcopy

import numpy as np
import pytest

from . import rail_navigation as nav


def example():
    return nav.read("rail_navigation")["examples"]["static_L6"]["supplied_records"]


def test_round_trip():
    fresh = nav.make()
    for name, trial in nav.read("rail_navigation")["examples"].items():
        rebuilt = fresh["examples"][name]
        for group in nav.GROUPS:
            row, _ = nav.recover(trial["supplied_records"], group)
            assert row == rebuilt["readers"][group] == trial["readers"][group]
            assert row["event_dates"] == [8, 11, 14, 17, 20]
            assert row["validation"]["untouched_pairs"] == 21
            assert abs(row["curvature"] - (0 if name == "flat" else 1 / 36)) < 1e-11


def test_hide_check_set():
    for group in nav.GROUPS:
        book = example()
        for i in nav.SITES:
            if i not in group[:3]:
                book[i]["echoes"] = {}
            if i not in group:
                book[i]["moving"] = []
        h, X = nav.survey(book, group)
        t, x = nav.track(X, h, book, group)
        assert len(x) == 5
        assert nav.validate(X, h, example(), group, t, x)["all_match"]


def test_local_clock_and_gain_changes():
    data = example()
    book = deepcopy(data)
    for n, a in enumerate(book.values()):

        def change(v, n=n):
            return (np.asarray(v) * (n + 1) + 17 - 5 * n).tolist()

        a["marks"] = change(a["marks"])
        a["echoes"] = {j: change(v) for j, v in a["echoes"].items()}
        a["moving"] = change(a["moving"])
        a["channels"] = (np.array(a["channels"]) * [n + 1, -1 / (n + 1), 1.75]).tolist()
    for g in nav.GROUPS:
        _, first = nav.recover(data, g)
        _, second = nav.recover(book, g)
        for a, b in zip(first, second, strict=True):
            np.testing.assert_allclose(a, b, atol=nav.TOL, rtol=0)


def test_mismatched_tag_and_bad_range():
    for kind in ("direction", "offset", "event", "tag", "channel"):
        b = example()
        if kind == "channel":
            b["C"]["channels"][3][1] += 0.1
        elif kind == "direction":
            b["C"]["echoes"]["E"][0] -= 0.1
            b["C"]["echoes"]["E"][1] += 0.1
        elif kind == "offset":
            b["A"]["echoes"]["J"] = [z + 0.01 for z in b["A"]["echoes"]["J"]]
        elif kind == "event":
            b["K"]["moving"][2] = b["K"]["moving"][1]
        else:
            b["F"]["marks"][1] += 0.1
        with pytest.raises(ValueError):
            nav.recover(b, "AJDK")


def test_flat_limit_and_monotonic_ratio():
    assert nav.radial(2, 3, 5, 10) == (5, 0.0)
    with pytest.raises(ValueError):
        nav.radial(2, 3, 5, 9)
    for z in [0.001, 0.01, 0.1]:
        a, b = [nav.optical(k, z) - nav.optical(1, z) for k in (2, 3)]
        R, H = nav.radial(2, 3, 2 * a, 2 * b)
        assert abs(R - 2) < 1e-10 and abs(H - z / 4) < 1e-10
