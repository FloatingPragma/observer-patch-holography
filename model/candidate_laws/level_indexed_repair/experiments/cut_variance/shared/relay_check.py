"""Read the delivered answers again without running the router or using its class finder."""

import gzip
import json
from fractions import Fraction
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = range(16)


def independent_classes(inside, outside):
    pairs = list(zip(inside, outside, strict=True))
    todo = set(CASES)
    groups = []
    while todo:
        connected = {min(todo)}
        while True:
            left = {inside[i] for i in connected}
            right = {outside[i] for i in connected}
            update = {i for i, (a, b) in enumerate(pairs) if a in left or b in right}
            if update == connected:
                break
            connected = update
        groups.append(sorted(connected))
        todo -= connected
    return groups


def cohort(book, homes, clear):
    return tuple(bytes(w & clear for w in book.get(h, b"")) for h in homes)


def ticket(book, meta, sender, receiver, ordinal):
    j = meta[sender]["near"].index(receiver)
    r = meta[receiver]["priority"].index(sender)
    target = ordinal - meta[sender]["sent"][j]
    assert target > 0
    found = []
    for h, op in [(sender, j), (receiver, r + 3)]:
        c = meta[h]["credit"]
        paid = 0
        for w in book.get(h, b""):
            if (w & 7) >= 3:
                c += 1
            if (w & 7) == op:
                paid += 1
                if paid == target:
                    found.append((c, w >> 3))
                    break
    assert len(found) == 2 and found[0][1] == found[1][1]
    return found[0][0], found[1][0], found[1][1] & 24


def slope_ratio(groups):
    return prod(
        Fraction(len(g)) ** sum(1 if i.bit_count() % 2 else -1 for i in g)
        for g in groups
    )


def run():
    shells = json.loads((HERE / "readings.json").read_bytes())["202/1500"]["location"]
    src = json.loads(
        gzip.decompress((HERE.parent / "books-202-1500.json.gz").read_bytes())
    )
    meta = {int(h): row for h, row in src["sites"].items()}
    runs = json.loads(gzip.decompress((HERE / "relay-books.json.gz").read_bytes()))
    summary = json.loads((HERE / "relay.json").read_bytes())
    for mode, raw in runs.items():
        books = [{int(h): bytes.fromhex(w) for h, w in row.items()} for row in raw]

        def sides(keep):
            return [
                [cohort(b, shells[8][k], keep) for b in books]
                for k in ("insideHomes", "outsideHomes")
            ]

        projected = independent_classes(*sides(63))
        assert projected == shells[8]["common"]["classes"]
        coarse = {i: min(g) for g in projected for i in g}
        extra = [ticket(book, meta, 188, 235, 627) for book in books]
        assert all((u, v) == (1876, 1862) for u, v, _ in extra)
        signal = [marked for _, _, marked in extra]
        recorded = [(coarse[i], signal[i]) for i in CASES]
        old_plus_reply = independent_classes(recorded, recorded)
        assert old_plus_reply == summary[mode]["augmented"]["classes"]
        # The remaining split is resolved by the same numbered ticket in all eight arms.
        collision = (2, 3, 6, 7, 10, 11, 14, 15)
        assert list(collision) in projected
        second = {i: ticket(books[i], meta, 26, 45, 630) for i in collision}
        if mode != "disabled":
            yes = 16 if mode == "truthful" else 8
            assert [i for i, (_, _, bit) in second.items() if bit] == [11]
            assert second[11] == (1886, 1909, yes)
        matched = [
            (recorded[i], second[i][2] if coarse[i] == min(collision) else None)
            for i in CASES
        ]
        full = independent_classes(*sides(255))
        assert (
            independent_classes(matched, matched)
            == full
            == summary[mode]["fullCompact"]["classes"]
        )
        for mask in (2, 11):
            probe = summary[mode]["arms"][mask]["nextProbe"]
            assert (
                probe["home"],
                probe["credit"],
                probe["side"],
                probe["ordinal"],
            ) == (45, 1911, 0, 639)
            assert (probe["payee"], probe["receipt"][:2]) == (66, [66, 1946])
            sent = probe["word"] >> 3
            assert sent == probe["receipt"][-1] >> 3
            expected = (
                0
                if mask == 2 or mode == "disabled"
                else (16 if mode == "truthful" else 8)
            )
            assert (sent & 24) == expected
        assert slope_ratio(full) == (3 if mode == "disabled" else Fraction(1, 7))
        assert slope_ratio(old_plus_reply) == (3 if mode == "disabled" else 1)
        print(
            mode,
            len(projected),
            len(old_plus_reply),
            len(full),
            "entropy slope = log(" + str(slope_ratio(full)) + ")/16",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    run()
