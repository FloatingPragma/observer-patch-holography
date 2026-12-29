"""Recover the two finite responses and the positive receipt-clock control."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
FACE = HERE.parent / "face_returns"
SIGNED = runpy.run_path(str(FACE / "signed/read.py"))
load, match = SIGNED["read"], SIGNED["match"]


def determinant(rows):
    a = [list(map(F, row)) for row in rows]
    value = F(1)
    for j in range(len(a)):
        pivot = next((k for k in range(j, len(a)) if a[k][j]), None)
        if pivot is None:
            return F(0)
        if pivot != j:
            a[pivot], a[j] = a[j], a[pivot]
            value = -value
        value *= a[j][j]
        for k in range(j + 1, len(a)):
            c = a[k][j] / a[j][j]
            for h in range(j, len(a)):
                a[k][h] -= c * a[j][h]
    return value


def hankel(seq, blocks):
    zero = ((0, 0, 0),) * 3
    return [
        [seq.get(i + j + 1, zero)[u][v] for j in range(blocks) for v in range(3)]
        for i in range(blocks)
        for u in range(3)
    ]


def matrix_series(counts, corners):
    return {
        n: tuple(tuple(counts[s, n, t] for t in corners) for s in corners)
        for n in sorted({n for _, n, _ in counts})
    }


def impulse(archive, corners, priority):
    sites = archive["ring"] + archive["rim"]
    arm = archive["priorities"][priority]
    orders, credits = Counter(), Counter()
    lengths = []
    for opening, codes in zip(product(range(3), repeat=6), arm["flights"], strict=True):
        for src, key in zip(corners, codes, strict=True):
            path = match(arm["books"][key], arm["roster"], sites, src, opening)
            lengths.append(len(path) - 1)
            counts = Counter()
            for step, dst in enumerate(path[1:-1], 1):
                if dst in corners:
                    assert step % 2 == 0
                    counts[dst] += 1
                    credits[src, counts[dst], dst] += 1
                    orders[src, step // 2, dst] += 1
    assert len(lengths) == 2187 and max(lengths) == 13 and arm["blank"] == []
    return orders, credits


def verify_flights():
    cal = load(PI / "joint/recurring_charge/books.json.gz")
    ref = load(SIGNED["RING"] / "books.json.gz")
    responses = []
    for folder, shift in [(FACE, 0), (FACE / "signed", 1)]:
        archive = load(folder / "books.json.gz")
        corners = archive["ring"][shift::2]
        for priority in (0, 1):
            contacts, credits = impulse(archive, corners, priority)
            if shift:
                land, *_ = SIGNED["observe"](archive, cal, ref, priority)
                assert contacts == land
            responses.append(
                (matrix_series(contacts, corners), matrix_series(credits, corners))
            )
    assert all(resp == responses[0] for resp in responses)
    contacts, credits = responses[0]
    assert set(contacts) == set(range(1, 7)) and set(credits) == {1, 2}
    assert contacts[6] == ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    assert credits[1] == ((204, 129, 93), (93, 204, 129), (129, 93, 204))
    assert credits[2] == ((41, 16, 16), (16, 41, 16), (16, 16, 41))
    assert abs(determinant(hankel(contacts, 6))) == 1
    assert determinant(hankel(contacts, 2)) == -817887699
    assert determinant(credits[2]) == 45625
    assert abs(determinant(hankel(credits, 2))) == 45625**2
    print("Paid-contact date: rank 18, terminal matrix I/729 at date 6.")
    print(
        "Receiver credit: rank 6, terminal count matrix has determinant 45625 at credit 2."
    )


def verify_control():
    data = load(HERE / "control.json.gz")
    old = load(PI / "photon/static_response/books.json.gz")
    sites = data["sites"]
    assert old["sites"][:12] == sites and all(
        data["chart"][str(u)] == old["chart"][str(u)] for u in sites
    )
    assert data["cases"]["off"] == [{}] * 80
    for src, expected, count in [
        (0, [4, 2] * 3, 2),
        (1, [4, 2, 2, 2, 2, 4, 2, 2, 2], 9),
    ]:
        rows = data["cases"][str(src)]
        expected_books = [
            {str(sites[int(i)]): tape for i, tape in shot.items()}
            for shot in old["groups"][f"near/{src}"]
        ]
        assert rows == 2 * expected_books
        ring = sites[:6]
        hands = old["initial"][:6].copy()
        tapes = []
        for block in (rows[:40], rows[40:]):
            received = []
            for words in block:
                path = match(
                    [words.get(str(u), "") for u in sites],
                    data["chart"],
                    sites,
                    ring[src],
                    hands,
                )
                for u in path[:-1]:
                    j = ring.index(u)
                    hands[j] = (hands[j] + 1) % 3
                paid = [u for u, v in zip(path, path[1:]) if v == ring[3]]
                raw = [
                    data["chart"][str(ring[3])][1][b - 3]
                    for b in bytes.fromhex(words.get(str(ring[3]), ""))
                    if b >= 3
                ]
                assert paid == raw
                received.extend(ring.index(u) for u in raw)
            assert hands == old["initial"][:6]
            tapes.append(received)
        assert tapes == [expected, expected]
        n = len(expected)
        assert (
            min(
                k
                for k in range(1, n + 1)
                if n % k == 0 and expected[:k] * (n // k) == expected
            )
            == count
        )
    print(
        "Continuing receiver 33360896: six alternating payers per 40 grants, then six again."
    )
    print(
        "Moving the repeated source by one station gives a 9-credit word twice; no grants give no receipts."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify_flights()
    verify_control()
