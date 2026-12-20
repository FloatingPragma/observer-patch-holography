"""Independent receipt, dependency, reset and controlled-contact checks."""

import json
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from . import exchange, law, packet, phase, records, turn


def saved(name):
    return json.loads((Path(__file__).parent / name).read_bytes())


def test_first_eligible_release_and_reset():
    result = phase.report()
    assert result == saved("phase.json")
    assert phase.choose(result) == [turn.TARGET, ("1990004", 1, 11, 16)]
    assert [
        sum(row["reset"][k] for row in result.values())
        for k in ("positive", "negative")
    ] == [4, 5]
    for _, info, tape, h in packet.load():
        w = turn.readings(info, tape, h)["words"].astype(int)
        debit = [0] + [
            sum(
                int(last)
                for last, row in zip(prior, current, strict=True)
                if row[-1] // 3 % 3 != 1
            )
            / 2
            for prior, current in zip(h[:-1], w[1:], strict=True)
        ]
        assert phase.reset(w, h)["removed"] == debit


def test_frozen_prediction_and_ordinary_null():
    assert turn.report() == saved("turn.json")
    expected = saved("turn_prediction.json")
    predicted = turn.prediction(*turn.basis()[:2])
    for key in turn.TURNS.keys() | {"zero"}:
        assert predicted["plus"][key] == pytest.approx(expected["plus"][key], abs=1e-11)
    for a, b in (("zero", "pi"), ("minus", "plus")):
        assert (predicted["plus"][a] + predicted["plus"][b]) / 2 == pytest.approx(
            expected["erased"], abs=1e-11
        )
    for key, r in turn.report().items():
        assert r["sign"] == (-1 if key == "pi" else 1)
        assert r["actual16"] == 1
        assert all(
            r["first"][name] is None for name in ("loads", "lo", "hi", "close", "rate")
        )


def ancestors(lab):
    """Walk backward solely by reciprocal slots. No global ordering."""
    visited = set()

    def visit(site, stop):
        if not stop:
            return
        peer = lab[site][stop - 1]
        pair = tuple(sorted((site, peer)))
        if pair in visited:
            return
        visited.add(pair)
        visit(site, stop - 1)
        visit(peer, lab[peer].index(site))

    visit(16, 3)
    return visited


def test_four_outcomes_and_actual_arms():
    report = exchange.report()
    assert report == saved("exchange.json")
    assert report["mask_changes"] == [3, 11]
    assert report["pi_minus_zero"] == {"lo": 1, "hi": 1, "close": 1}
    for key, (info, tape, h) in exchange.load():
        records.verify(info, tape, h)
        x = turn.readings(info, tape, h)
        row = report["arms"][key]
        p = row["conditional"]
        missing = key == "pi"
        lab = tape["lab"][2].tolist()
        assert lab[16] == [7, 6, 11]
        assert lab[11] == ([12, 16, 10] if missing else [16, 10, 12])
        if missing:
            assert lab[12][0] == 11
        assert ancestors(lab) == set(map(tuple, p["past"]))
        assert [(i, v) for i, v in enumerate(x["loads"][1]) if v != 1] == [
            (12, 0),
            (19, 2),
        ]
        assert p["loads"] == [
            int(not (missing and not a and b))
            for a, b in product((False, True), repeat=2)
        ]
        assert p["mean"] == (0.75 if missing else 1)
        assert row["ordinary16"] == [40, 40, 40]
        assert row["exchanged16"] == [40, 40, 28 if missing else 40]
        assert row["peer_word"] == (12 if missing else 40)
        assert row["gain11"] == int(missing)
        assert tape["lo"][2, 9] < tape["hi"][2, 9]
        assert tape["lo"][2, 10] > tape["hi"][2, 10]


def test_controls_reject_wrong_orders_and_interventions():
    info, tape, h = dict(exchange.load())["pi"]
    wrong = tape["lab"].copy()
    wrong[2, 11] = wrong[2, 11, ::-1]
    with pytest.raises(ValueError):
        records.verify(info, {**tape, "lab": wrong}, h)
    with pytest.raises(ValueError, match="unknown offer"):
        law.simulate(0, 1990003, exchange=(3, 11))
    with pytest.raises(ValueError, match="settled before"):
        law.simulate(0, 1990001, exchange=exchange.EXCHANGE)
