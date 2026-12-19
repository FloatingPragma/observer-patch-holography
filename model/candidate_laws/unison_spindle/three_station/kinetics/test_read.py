"""Replay the checked-in 1804 transfer stream and audit saved statistics."""

import json
from math import exp, sqrt
import numpy as np
from . import read


def observed():
    return json.loads((read.HERE / "read.json").read_bytes())


def test_decode_and_track_from_local_order():
    root = read.HERE.parent
    info = json.loads((root / "settlements/000/home.json").read_bytes())
    release = json.loads((root / "measurements.json").read_bytes())["release"]
    expected = observed()["L3-1804"]
    assert info["records_sha256"] == release["record"]
    assert expected["receipts"] == release["receipts"]
    events, counts = read.locate(info)
    compare = read.statistics(read.groups(events))
    assert read.selected(events) == expected["selected"]
    assert len(expected["selected"]) == 11
    assert all(d and move for *_, d, move in expected["selected"])
    assert read.lengths(info) == expected["survival"]
    for k in counts:
        assert counts[k] == expected["counts"][k]
    for k, group in compare.items():
        for mode, values in group.items():
            for field, v in values.items():
                np.testing.assert_allclose(
                    v, expected["results"][k][mode][field], rtol=1e-11
                )
    # Independent within-home stream, close each uninterrupted visit at the
    # first move, encounter with a discrepancy or end of that home's book.
    answers = []
    balance = 0
    var = 0
    for h, stream in enumerate(read.records.sphere._codes(info).tolist()):
        prior = None
        for slot, word in enumerate(stream):
            b, tail = divmod(word, 9)
            u, v = divmod(b, 3)
            x, y = divmod(tail, 3)
            if prior is not None:
                assert u != 1
                if v == 1:
                    forward = (
                        info["partners"][h][slot % 3] != info["partners"][h][prior % 3]
                    )
                    answers.append((h, slot, prior, forward, y != 1))
                    var += (1 + (slot - prior - 1) % 3) ** 2
                    if x == 1:
                        balance += 7 * int(not forward)
                        prior = None
                else:
                    balance += 2 ** ((slot - prior - 1) % 3)
                    prior = None
            if u == 1 and x != 1:
                balance -= 1
                prior = slot
        if prior is not None:
            balance += 2 ** ((len(stream) - prior - 1) % 3)
    assert balance == counts["innovation"]
    assert var == counts["variance"]
    np.testing.assert_array_equal(
        answers, np.column_stack([events[i] for i in (0, 1, 2, 5, 6)])
    )


def test_panels_and_stopping_bounds():
    rows = observed()
    for row in rows.values():
        c = row["counts"]
        assert (
            c["innovation"]
            == 7 * c["reverse"]
            + c["collision_credit"]
            + c["stop_credit"]
            - c["arrivals"]
        )
        assert abs(c["innovation"]) < row["innovation_limit"]
        direct = row["results"]["all"]
        assert direct["aligned"]["n"] == c["decoded"]
        assert (
            direct["aligned"]["yes"]
            == direct["forward"]["yes"]
            + direct["reverse"]["n"]
            - direct["reverse"]["yes"]
        )
        assert direct["aligned"]["limits"][1] < 0.55
        assert row["results"]["first"]["reverse"]["n"] == 0
        assert row["survival"]["1"] == [c["continued"], direct["forward"]["yes"]]
        for group in row["results"].values():
            for panel in group.values():
                n = panel["n"]
                if n == 0:
                    continue
                for bound in panel["limits"]:
                    error = panel["yes"] - n * bound
                    test = exp(2 * error**2 / (read.N0 + n)) / sqrt(1 + n / read.N0)
                    np.testing.assert_allclose(test * read.PANEL_ERROR, 1, rtol=1e-10)
    for k, count in rows["pooled"]["counts"].items():
        assert count == sum(rows[name]["counts"][k] for name in read.larger.KEYS)
