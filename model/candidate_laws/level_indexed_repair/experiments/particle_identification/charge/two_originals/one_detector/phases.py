"""Exact image of the two source classes for grounded, additive phase readings."""

import gzip
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIRS = ((6, 4), (12, 34))


def check_certificate(case, doors):
    size = len(doors)
    digit = case["weights"]
    modulus = case["modulus"]
    order = 6 if case["groundLocalReplacement"] else 12
    assert order == case["order"] and len(digit) == len(case["fullTurns"]) == size
    # Any sink outside this complete working roster has the common phase zero.
    for u, neighbours in enumerate(doors):
        assert len(neighbours) == 3
        assert (
            3 * digit[u] - sum(digit[v] for v in neighbours if v < size)
        ) % modulus == 0
    assert all(digit[a] == digit[b] for a, b in PAIRS)
    assert Fraction((digit[6] - digit[12]) % modulus, modulus) == Fraction(1, order)

    # The integer relation supplies the upper bound for phases of arbitrary order.
    turns = case["fullTurns"]
    balance = [3 * n for n in turns]
    for u, neighbours in enumerate(doors):
        for v in neighbours:
            if v < size:
                balance[v] -= turns[u]
    m, n, parked = case["relations"]
    for coefficient, (a, b) in zip((m, n), PAIRS, strict=True):
        balance[a] += coefficient
        balance[b] -= coefficient
    if case["groundLocalReplacement"]:
        assert digit[5] == 0
    else:
        assert parked == 0
    balance[5] += parked
    required = [0] * size
    required[6], required[12] = order, -order
    assert balance == required


def pooled_phase(config, trial, digit, modulus):
    """Read at Ada's catch, excluding the subsequent 0→11→0 inquiry."""
    doors = config["opening"]["doors"]
    value = digit[0]  # New holding witnessed by Ada on her first credit.
    assert trial["caught"]["0"]["credit"] == trial["caught"]["0"]["stock"] == 1
    movement = Counter()
    for text, book in trial["paid"].items():
        u = int(text)
        before = bytes.fromhex(config["mount"].get(text, {}).get("words", ""))
        after = bytes.fromhex(book["words"])
        assert after.startswith(before)
        sides = [b % 8 for b in after[len(before) :] if b % 8 < 3]
        if u in (0, 11):
            assert len(sides) == 1 and doors[u][sides[0]] == (11 if u == 0 else 0)
            continue
        for side in sides:
            v = doors[u][side]
            value += digit[u] - digit[v]
            movement[u] += 1
            movement[v] -= 1
    assert movement[0] == -1 and sorted(x for x in movement.values() if x) == [-1, 1]
    return value % modulus


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    cases = json.loads((HERE / "phase-classes.json").read_text())
    assert [c["groundLocalReplacement"] for c in cases] == [False, True]
    doors = data[0]["opening"]["doors"][:38]
    for case in cases:
        check_certificate(case, doors)
        d, m = case["weights"], case["modulus"]
        checked = 0
        for config in data:
            assert config["opening"]["doors"][:38] == doors
            for name, trial in config["trials"].items():
                value = pooled_phase(config, trial, d, m)
                assert value == d[int(name)]
                checked += 1
        assert checked == 64
        print(
            f"{checked} pooled payment histories: sharp relative order {case['order']}; "
            f"pocket readings {[d[i] for i in (6, 4, 12, 34, 5)]} modulo {m}."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
