"""Compare two local readings of the same flight before and after late commissioning."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
plate = run_path(str(HERE.parent / "read.py"))
MASKS = plate["MASKS"]
PAIRS = plate["PAIRS"]


def incoming(run, data, receiver, payer):
    """Read the locally named incoming door, keeping its place on the receipt clock."""
    side = data["chart"][str(receiver)][1].index(payer)
    receipts = [
        word
        for word in bytes.fromhex(run["books"].get(str(receiver), ""))
        if 3 <= (word & 7) <= 5
    ]
    return [
        (credit, word >> 3)
        for credit, word in enumerate(receipts, 1)
        if (word & 7) == 3 + side
    ]


def measure(run, data):
    _, source, near, *_ = data["science"]
    last_payer, far = data["science"][-3:-1]
    front = incoming(run, data, near, source)
    back = incoming(run, data, far, last_payer)
    if not front:
        assert not back
        return None, None
    credit, ink = front[0]
    assert credit == 1 and ink in MASKS
    # This first payment precedes every late mounting and the far receipt.
    receipt = run["contacts"][run["prefix"] - 1]
    assert receipt[:2] == [source, near] and receipt[3] >> 3 == ink
    near_sign = int(plate["majority"](ink, 3))
    if not back:
        return near_sign, None
    assert len(back) == 1 and back[0][0] == 2
    far_sign = {2: 1, 4: -1}.get(back[0][1].bit_count(), 0)
    return near_sign, far_sign


def pole(signal, axis):
    return plate["majority"](signal, axis)


def pooled(shots, axis):
    return Counter(outcome for s, outcome in shots.items() if pole(s, axis))


def check_level(level, data, old):
    # The original independent reader matches every book to its neighbour,
    # the opening prefix, commissioning branch, stopped, blank and dark trials.
    plate["verify"](level, data, old)
    arms = data["arms"]
    for setting, ref in product(PAIRS, (3, 12)):
        shots = {
            s: measure(arms[f"{s}/{setting}/{ref}/open"], data) for s in MASKS
        }
        assert all(n == int(pole(s, 3)) for s, (n, _) in shots.items())
        for offered in PAIRS:
            hist = pooled(shots, offered)
            assert hist.total() == 4
            near_plus = sum(n * count for (n, _), count in hist.items())
            assert near_plus == {3: 4, 12: 0}.get(offered, 2)
            conclusive = sum(count for (_, sign), count in hist.items() if sign == 1)
            expected_plus = {setting: 2, 15 ^ setting: 0}.get(offered, 1)
            assert conclusive == expected_plus
            # With a common pair index available, a one-bit sender can
            # reproduce the complete joint outcome on every enrolled pole.
            decoded = Counter()
            for base in (1, 2, 4, 8):
                choices = [s for s in (base, 15 ^ base) if pole(s, offered)]
                assert len(choices) == 1
                decoded[shots[choices[0]]] += 1
            assert decoded == hist

        if setting in (5, 10, 9, 6):
            assert set(shots.values()) == set(product((0, 1), (-1, 0, 1)))
        if setting == 5 and ref == 12:
            witnesses = (1, 2, 11, 4, 8, 14)
            assert [shots[s] for s in witnesses] == [
                (1, 1), (1, 0), (1, -1), (0, 1), (0, 0), (0, -1)
            ]
            print(f"Level {level}, fixed AC: {len(set(shots.values()))} joint outcomes.")
            for offered in (3, 12, 5, 10):
                print(f"  pole {offered}: {sorted(pooled(shots, offered).items())}")

    for s in MASKS:
        early = int(pole(s, 3))
        assert measure(arms[f"{s}/9/12/blank"], data) == (early, 0)
        assert measure(arms[f"{s}/9/12/stop"], data) == (early, None)
        assert measure(arms[f"{s}/9/12/dark"], data) == (None, None)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    current = plate["books"](HERE.parent / "books.json.gz")
    original = plate["books"](HERE.parents[1] / "books.json.gz")
    assert set(current) == {"1", "202"}
    for level, data in current.items():
        check_level(level, data, original[f"{level}/22"]["arms"])
