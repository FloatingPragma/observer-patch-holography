"""Check race prefixes and every sale, refund and acknowledgement ticket."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def archive(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def counts(books, chart):
    issued, received = Counter(), Counter()
    for key, tape in books.items():
        u = int(key)
        for tag in bytes.fromhex(tape):
            if tag < 3:
                issued[u, chart[key][0][tag]] += 1
            else:
                assert tag < 6
                received[chart[key][1][tag - 3], u] += 1
    assert issued == received
    return issued


def payments(*links):
    return Counter(links)


def check():
    data = archive(HERE / "books.json.gz")
    prior = archive(HERE.parent / "common.json")
    settings = archive(HERE.parents[1] / "phase_source/tickets.json.gz")
    chart = data["chart"]
    expected = {}
    for n in (354, 355):
        for schedule, sale in (
            ("ordinary", 1 + (n == 355)),
            ("pilotFirst", 1),
            ("scienceFirst", 2),
        ):
            expected[f"{n}/untouched/marker/{schedule}/False"] = sale
        expected[f"{n}/untouched/both/ordinary/False"] = 2
    expected["354/untouched/marker/ordinary/True"] = 2
    for n in (356, 358):
        for mode in ("long", "short"):
            expected[f"{n}/{mode}/marker/ordinary/False"] = 1 + (
                n == 358 or mode == "short"
            )
    assert expected.keys() == data["cases"].keys()
    for key, row in data["cases"].items():
        dose, mode, when, order, replacement = key.split("/")
        earlier = (
            prior["cases"][dose]["arms"][order]
            if mode == "untouched"
            else settings["cases"][dose]["benches"][mode]["combined"]
        )
        reference_chart = prior["chart"] if mode == "untouched" else settings["chart"]
        race = row["race"]
        for u, tape in race.items():
            assert earlier[u].startswith(tape) and chart[u] == reference_chart[u]
        counts(race, chart)
        # Calculate the available second sale from the receiver's original book.
        word = bytes.fromhex(race["195"])
        assert word[:3] == bytes([1, 4, 2])
        assert set(word[3:]) <= {3, 5} and word.count(3) == 1 and word.count(5) <= 1
        if when == "marker":
            assert word[-1] == 3
        else:
            assert race == earlier
        assert row["replacement"] == int(replacement == "True")
        amount = 1 + word.count(5) + row["replacement"]
        assert amount == expected[key]
        signal = payments((195, 152))
        if amount == 2:
            signal[195, 240] += 1
        assert row["local"]["accepted"] == amount
        assert counts(row["local"]["books"], chart) == signal
        # The refund starts the same close in every arm.
        assert row["alignment"] == {"152": 1, "154": 1, "197": 1}
        notice = row["notice"]
        assert counts(notice, chart) == payments(
            (152, 119),
            (152, 117),
            (117, 154),
            (154, 193),
            (154, 197),
            (197, 244),
            (197, 240),
        )
        for u in (117, 154, 197):
            local = bytes.fromhex(notice[str(u)])
            assert local[0] >= 3 and all(v < 3 for v in local[1:])
        assert notice == next(iter(data["cases"].values()))["notice"]
        target = payments((240, 293))
        if amount == 2:
            target[240, 195] += 1
        assert row["remote"]["accepted"] == amount
        assert counts(row["remote"]["books"], chart) == target
        assert row["bid"]["fresh"] == [0, 2 - amount]
        assert counts(row["bid"]["books"], chart) == payments((240, 293), (240, 195))
    print(
        "13 gate receipts, refundable markers and remote prices verified against both endpoints."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
