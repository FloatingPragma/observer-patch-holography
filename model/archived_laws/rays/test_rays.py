"""Regression checks on the marked protocol and the two different references."""

from itertools import islice
import json
from pathlib import Path

import pytest

from model.evaluation.scorecard import check_card
from . import instrument, law, projection
from .returns import signs
from .run import RECORDS, SEEDS, calibration, release
from .screen import screens


def test_standard_scorecard():
    text = Path(__file__).with_name("SCORECARD.md").read_text(encoding="utf-8")
    check_card(text, archived=True)
    assert text.count("| Deferred |") == 31


def test_all_views_and_calibrated_pulses():
    assert projection.check() == dict(scripts=1884, subsets=14424, dot_product_lists=21)
    result = instrument.check()
    assert result["turns"] == 60 and result["words"] == 24
    assert result["checked_bins"] == 4056 and result["margin_floor"] > 0


@pytest.mark.parametrize("index", SEEDS)
def test_incremental_replay(index):
    book = list(release(index))
    assert [s["homes"] for s, _ in book] == [20, 80]
    assert [s["prefixes"] for s, _ in book] == [120, 920]
    assert [s["a3_minimum_bits"] for s, _ in book] == [3516, 104706]
    assert all(s["matched_release"] for s, _ in book)


def test_opening_assignment_and_readback():
    code = calibration()
    for mesh, home in zip(islice(screens(), 2), (9, 36), strict=True):
        for mode in ("live", "single", "reuse"):
            args = (mesh, 6, (0, 1, 0), mode)
            outcome = law.run(*args)
            assert law.run(*args, reverse=True) == outcome
            measured, logs = outcome
            assert all(home not in authors for authors, _ in measured.values())
            x, y, z = signs(logs[home], code)
            if mode == "reuse":
                assert x == z
            _, swapped = law.run(*args, swap=True)
            assert signs(swapped[home], code) == (-x, -y, -z)
            empty, quiet = law.run(*args, setting=law.phi)
            assert not empty and not any(quiet.values())


def test_reissue_rejects_changes():
    key = (6, 1)
    left, right = list(calibration())[:2]
    accepted = law.repair((left, right), lambda: 1)
    assert accepted == (right, right)
    book = {}
    assert law.receive(book, key, accepted)
    assert not law.receive(book, key, accepted)
    with pytest.raises(ValueError, match="inconsistent duplicate"):
        law.receive(book, key, (left, left))


def test_return_receipt():
    trials = json.loads((RECORDS / "returns.json").read_text())["trials"]
    assert [(r["observer"], r["samples"]) for r in trials] == [(9, 1024), (36, 64)]
    for data in trials:
        for row in data["counts"]:
            counts = row["triples"]
            assert sum(counts.values()) == data["samples"]
            assert row["same_endpoints"] == sum(
                n for xyz, n in counts.items() if xyz[0] == xyz[2]
            )
            assert (row["same_endpoints"] == data["samples"]) == (
                row["mode"] == "reuse"
            )


def test_causal_orders():
    from .geometry import causet

    rows = causet.check()
    receipt = Path(causet.__file__).with_suffix(".json")
    assert json.loads(json.dumps(rows)) == json.loads(receipt.read_text())
    for row in rows:
        assert row["events"] == 120
        assert row["eligible"]["ordered_pairs"] == 3320
        assert row["unique_only"]["ordered_pairs"] == 1800


def test_completion_balance():
    from . import stationarity

    rows = stationarity.check()
    assert json.loads(json.dumps(rows)) == json.loads(
        (RECORDS / "stock.json").read_text()
    )
    assert sum(row["unconditional"]["nonempty_prefixes"] for row in rows) == 2080
    assert all(row["unconditional"]["saturated"] == 0 for row in rows)
    hist = rows[0]["full_first_write"]["completion_histogram"]
    assert hist == {"755884953600": 8, "1187819212800": 8}
    assert 7 * 1187819212800 == 11 * 755884953600
