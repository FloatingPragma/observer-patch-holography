"""Read the native receiver and check two compatible effective extensions."""

import gzip
import json
from fractions import Fraction
from itertools import product
from pathlib import Path


def capture_ranks():
    path = Path(__file__).resolve().parents[2] / "capture_clock" / "isolated.json.gz"
    with gzip.open(path) as stream:
        data = json.load(stream)
    receiver = str(8 * 4**202 + 18)
    payer = 8 * 4**202 + 29
    assert int(receiver) == data["receiver"]
    assert all(route[-2:] == [payer, int(receiver)] for route in data["signals"])
    for priority, short, pilots in product(range(2), repeat=3):
        prefix = f"{priority}/{short}/{pilots}/"
        incoming = data["rosters"][priority][receiver]["incoming"]
        for timing, expected in [("long", (2, 1, 3)), ("short", (3, 1, 3))]:
            for opening in ["", "standard", "blank"]:
                offsets = (0,) if opening == "blank" else (0, 2, 4)
                for offset in offsets:
                    arm = "pilots" if opening == "blank" else f"{opening}{offset}"
                    raw = data["rows"][prefix + arm]["queries"][timing][receiver]
                    word = bytes.fromhex(raw)
                    assert all(b < 6 for b in word)
                    payers = [incoming[b - 3] for b in word if b >= 3]
                    if opening == "blank":
                        assert payer not in payers and len(payers) == 2
                    else:
                        assert payers[:3].count(payer) == 1
                        assert payers.index(payer) + 1 == expected[offset // 2]


def multiply(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def tensor(a, b):
    return [[v * w for v in row for w in bank] for row in a for bank in b]


def action(prior, seen, hidden, family):
    # Visible Kraus operators use denominator 25 throughout. A previous 1
    # switches the measurement basis. The hidden alternatives are incoherent.
    basis = ((3, 4), (-4, 3)) if prior == 1 else ((5, 0), (0, 5))
    side = seen ^ hidden
    k = [[int(i == side) * (3, 4)[hidden] * v for v in basis[side]] for i in range(2)]
    if family is None:
        return k
    shift = (1 + seen + hidden + (prior == 1)) % 3
    unitary = [
        [int(i == (j + shift) % 3) * (-1) ** family[j] for j in range(3)]
        for i in range(3)
    ]
    return tensor(k, unitary)


def effect(first, second, family):
    grams = []
    for first_hidden, second_hidden in product(range(2), repeat=2):
        leaf = multiply(
            action(first, second, second_hidden, family),
            action(None, first, first_hidden, family),
        )
        grams.append(multiply(list(zip(*leaf)), leaf))
    return [[sum(entry) for entry in zip(*rows)] for rows in zip(*grams)]


def main():
    capture_ranks()
    spectra = ((1, 1, 1), (1, 2, 3))
    identity = [[int(i == j) for j in range(3)] for i in range(3)]
    total = [[0, 0], [0, 0]]
    for first, second in product(range(2), repeat=2):
        visible = effect(first, second, None)
        for family in spectra:
            assert effect(first, second, family) == tensor(visible, identity)
        total = [[a + b for a, b in zip(x, y)] for x, y in zip(total, visible)]
    assert total == [[25**4, 0], [0, 25**4]]

    def bright(masses, delay, reference):
        return sum(Fraction((reference + (-1) ** (d * delay)) ** 2, 12) for d in masses)

    assert [bright(s, 0, 1) for s in spectra] == [1, 1]
    balanced = [bright(s, 1, 1) for s in spectra]
    assert balanced == [0, Fraction(1, 3)]
    assert all(
        (bright(s, 1, 1) + bright(s, 1, -1)) / 2 == Fraction(1, 2) for s in spectra
    )
    print("Receiver ranks 2,1,3 and 3,1,3; direct and blank controls verified.")
    print("Four adaptive leaf effects agree exactly. P+ at mt = pi: 0 and 1/3.")


if __name__ == "__main__":
    main()
