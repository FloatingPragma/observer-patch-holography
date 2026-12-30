"""Read the two ends of the paid route, the outlet clocks and their held purchase."""

import gzip
import json
from itertools import accumulate
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parents[1] / "receipt_phase/read.py"))
W, N, P, Z = 32670721, 33358336, 33363969, 33358343
O, K, R = (CLOCK[key] for key in ("O", "K", "R"))
PERIOD = 368


def rotation(reference, row):
    # cycle() requires two identical, complete periods and verifies the tickets.
    return CLOCK["rotation"](reference, CLOCK["cycle"](row, PERIOD))


def due_price(row, expected, graph):
    u, v, op, inc, ordinal, credit = row["ticket"]
    assert len(row["ticket"]) == 6
    assert (u, v) == (W, N) and ordinal > 0 and credit > 0
    assert graph[str(u)][0][op] == v and graph[str(v)][1][inc - 3] == u
    assert row["cost"] == expected
    assert row["books"] == {str(W): bytes([op]).hex(), str(N): bytes([inc]).hex()}


def measure(row):
    stops = row["stops"]
    tickets = row["flight"]["tickets"]
    assert [(t[0], t[1]) for t in tickets[5:]] == [(32670726, W), (W, N), (N, P)]
    shifts = {}
    for label in ("W", "N", "P"):
        arms = stops[label]
        shifts[label] = catch_gain(arms)
        assert arms["release"]["initial"] == arms["parked"]["initial"]
    assert shifts == {"W": 0, "N": 248, "P": 8}
    for mode, price in (("release", 0), ("parked", 1)):
        due_price(row["due"][mode], price, stops["W"]["parked"]["graph"])

    ref = CLOCK["cycle"](stops["P"]["parked"], PERIOD)
    sources = {label: rotation(ref, arm) for label, arm in row["sources"].items()}
    assert sources == {"N": 248, "W": 0, "Z": 0, "T": 1}
    increments = {label: rotation(ref, arm) for label, arm in row["pairs"].items()}
    assert increments == {"W+P": 8, "2N": 128}
    difference = (increments["W+P"] - increments["2N"]) % PERIOD
    reference = (sources["N"] - sources["Z"]) % PERIOD
    assert difference == reference == 248
    assert difference == (shifts["W"] + shifts["P"] - 2 * shifts["N"]) % PERIOD
    assert PERIOD % 16 == 0 and difference % 16 == reference % 16 == 8

    appointments = {}
    for affordable, other in (("W+P", "2N"), ("2N", "W+P")):
        gate = next(i for i in range(PERIOD)
                    if ref[(i + increments[affordable]) % PERIOD] == 1
                    and ref[(i + increments[other]) % PERIOD] == 0) + 22
        endpoints = set()
        for label, price in ((affordable, 0), (other, 1)):
            arm = row["bids"][affordable][label]
            CLOCK["audit"](arm)
            CLOCK["close_price"](arm, gate, price)
            endpoints.add(tuple(arm["bid"]["ticket"][:2]))
        assert endpoints == {(O, W)}
        appointments[affordable] = gate
    return shifts, increments, appointments


def catch_gain(arms):
    assert arms["release"] == arms["replacement"]
    return rotation(CLOCK["cycle"](arms["parked"], PERIOD), arms["release"])


def alternate_receivers(archive, original):
    assert set(archive) == {f"{width}/{sense}/{site}"
                            for width, sense in ((5, 1), (6, -1)) for site in ("W", "Z")}
    for key, example in original.items():
        transfer = {}
        original_before = example["stops"]["N"]
        original_after = example["stops"]["P"]
        for label, receiver in (("W", W), ("P", P), ("Z", Z)):
            if label == "P":
                before, after = original_before, original_after
            else:
                other = archive[f"{key}/{label}"]
                assert [N, receiver] == other["flight"]["tickets"][7][:2]
                before, after = other["before"], other["after"]
            first, last = catch_gain(before), catch_gain(after)
            assert first == 248 and last == (8 if label == "P" else 0)
            transfer[label] = (last - first) % PERIOD
        assert transfer == {"W": 120, "P": 128, "Z": 120}
        assert sum(transfer.values()) == PERIOD and PERIOD % 3 != 0
        print(key, "three paid fork increments W/P/Z", [transfer[k] for k in ("W", "P", "Z")])


def from_loading(row):
    payers = row["graph"][str(O)][1]
    signal = 3 + payers.index(R)
    setup = CLOCK["audit"](row)["setup"].count(signal)
    return tuple(accumulate((setup, *CLOCK["observed"](row))))


def order_checks(repeats, original):
    assert set(repeats) == set(original)
    for key, sample in repeats.items():
        assert sample["flight"] == original[key]["flight"]
        rows = sample["rows"]
        blank = CLOCK["cycle"](original[key]["stops"]["P"]["parked"], PERIOD)
        shifts = {label: rotation(blank, arm) for label, arm in rows.items()}
        assert shifts == {"23P": 184, "23N": 184, "46W": 0, "46N": 0, "46Z": 0}
        assert PERIOD // gcd(PERIOD, 128) == 23 and PERIOD // gcd(PERIOD, 248) == 46
        first_difference = {}
        for first, second in (("23P", "23N"), ("46N", "46W"), ("46N", "46Z")):
            a, b = rows[first], rows[second]
            assert CLOCK["cycle"](a, PERIOD) == CLOCK["cycle"](b, PERIOD)
            gaps = [x-y for x, y in zip(from_loading(a), from_loading(b), strict=True)]
            assert len(gaps) == 758 and set(gaps) == {1}
            assert a["books"][str(O)] == b["books"][str(O)]
            first_difference[first + "/" + second] = next(i for i, v in enumerate(gaps) if v)
        print(key, "equal recurring words; first distinct cumulative closure", first_difference)


def main():
    with gzip.open(HERE / "books.json.gz") as stream:
        archive = json.load(stream)
    assert set(archive) == {"5/1", "6/-1"}
    for case, row in archive.items():
        shifts, increments, gates = measure(row)
        print(case, "actual W/N/P", list(shifts.values()), "W+P and 2N",
              [increments["W+P"], increments["2N"]], "gates", gates)
    with gzip.open(HERE / "branches.json.gz") as stream:
        alternate_receivers(json.load(stream), archive)
    with gzip.open(HERE / "repeats.json.gz") as stream:
        order_checks(json.load(stream), archive)
    if (HERE / "replay.json").is_file():
        deck = json.loads((HERE / "replay.json").read_text())
        assert deck["id"] == "fork-receipt-clock" and len(deck["frames"]) == 4
        assert all((HERE / frame["evidence"]).is_file() for frame in deck["frames"])
        values = [[item["value"] for item in frame["values"]] for frame in deck["frames"]]
        assert values == [["0 / 248 / 8", "0 / 1"], ["8 / 128", "8"], ["0 / 1", "1 / 0"],
                          ["120 / 128 / 120", "23 / 46"]]


if __name__ == "__main__":
    assert __debug__
    main()
