"""Reconstruct the five prices from witness receipts and compare their source dependence."""

from collections import Counter
from itertools import product
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
LOSS = runpy.run_path(str(HERE.parent / "read.py"))
METERS = (417, 1606, 160, 167, 162)


def read_tasks(raw, rosters, meter):
    success = []
    witnesses = set(rosters[str(meter)])
    for trial in raw:
        paid = LOSS["tickets"](trial, rosters)
        received = set()
        for w in witnesses:
            payers = LOSS["incoming"](trial, rosters, w)
            assert len(payers) in (1, 2) and payers[-1] != meter
            assert paid[payers[-1], w] == 1 and payers[-1] in rosters[str(w)]
            if len(payers) == 2:
                assert payers[0] == meter
                received.add(w)
        assert sum(v for (sender, _), v in paid.items() if sender == meter) == len(
            received
        )
        success.append(received == witnesses)
    assert success in (
        [False, False, False, True, True],
        [False, False, False, False, True],
    )
    return success.index(True)


def branch_sides(row):
    return {
        (bytes.fromhex(trial["1984"])[0], bytes.fromhex(trial["1628"])[0])
        for trial in row["1606"]
    }


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    quiet = LOSS[
        "measure"
    ]()  # Includes both real source issues and each flight's route.
    rosters = data["rosters"]
    prices = {
        key: tuple(read_tasks(row[str(m)], rosters, m) for m in METERS)
        for key, row in data["cases"].items()
    }
    for m in METERS:
        assert read_tasks(data["standards"][str(m)], rosters, m) == 3
    assert prices["8/000/dark"] == (4,) * 5
    pattern = Counter()
    equal_books = []
    for delay, a, b, g in product((8, 20), (0, 1), (0, 1), (0, 1)):
        prefix = f"{delay}/{a}{b}{g}/"
        dark = prices[prefix + "dark"]
        assert dark == (4 - a, 4 - b, 4, 4 - g, 4)
        changes = {}
        for source in ("dark", "one", "other", "pair"):
            first = int(source in ("one", "pair"))
            second = int(source in ("other", "pair"))
            assert branch_sides(data["cases"][prefix + source]) == {
                (0 if first else 2, second)
            }
            science = original["cases"][prefix + source]["science"]
            assert science.get("1984", "") == ("0502" if first else "")
            assert science.get("1628", "") == ("0400" if second else "")
            n = a * first + b * second
            expected = (
                first * (1 - a),
                second * (1 - b),
                int(n > 0),
                int(n == 2 and not g),
                int(n == 2 and g),
            )
            changes[source] = tuple(
                x - y for x, y in zip(dark, prices[prefix + source])
            )
            assert changes[source] == expected and sum(expected) == first + second
            assert quiet[delay, source, a, b, g] == int(not (n and g))
        pair = data["cases"][prefix + "pair"]
        local = data["localPairs"][prefix[:-1]]
        assert branch_sides(local) == {(2, 0)}
        assert (
            tuple(read_tasks(local[str(m)], rosters, m) for m in METERS)
            == prices[prefix + "pair"]
        )
        # First fresh paid side on the fully funded task, seen in each meter's own suffix.
        distinguishing = {
            m
            for m in METERS
            if pair[str(m)][4][str(m)][:2] != local[str(m)][4][str(m)][:2]
        }
        assert distinguishing == {
            m for m, yes in zip(METERS, (a, b, a * b, a * b * g, 0)) if yes
        }
        pattern[len(distinguishing)] += 1
        if pair == local:
            equal_books.append(prefix[:-1])
        cross = tuple(
            p - x - y
            for p, x, y in zip(changes["pair"], changes["one"], changes["other"])
        )
        assert cross == (0, 0, -a * b, a * b * (1 - g), a * b * g)
    print("64 source and shutter settings. The five grant savings sum to 0, 1, 1, 2.")
    print("Source-off local pair matches all 16 price vectors.")
    print(
        "Number of meters distinguishing that pair by first fresh issue:",
        sorted(pattern.items()),
    )
    print(
        "Pairs with all five fresh assay books equal to the local replacement:",
        equal_books,
    )
    shifted = json.loads(gzip.decompress((HERE / "shifted.json.gz").read_bytes()))
    assert (
        tuple(read_tasks(shifted[str(m)], rosters, m) for m in METERS)
        == prices["8/000/pair"]
    )
    assert (
        branch_sides(shifted) == branch_sides(data["cases"]["8/000/pair"]) == {(0, 1)}
    )
    print("Two branch reports identify all 64 preparations at a matched reset.")
    print(
        "A two-door change on the source-off control copies both reports and all five prices."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
