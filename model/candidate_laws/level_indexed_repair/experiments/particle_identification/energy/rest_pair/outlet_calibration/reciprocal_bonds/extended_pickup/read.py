"""Verify the B capture, nine opening and closing hands, and the two-buyer bound."""

import gzip
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
B, N, K = 32674330, 32674335, 32674328
DOSE = 5421
CREW = (
    32674315,
    32674317,
    32674318,
    32674325,
    32674326,
    B,
    32674404,
    32674418,
    32674429,
)
TURNS = dict(zip(CREW, (1176, 147, 441, 1155, 385, 2584, 503, 496, 333), strict=True))
BOTH = dict(zip(CREW, (1545, 2226, 1257, 1227, 409, 2731, 647, 541, 396), strict=True))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def hands(rows, roster):
    result = {}
    for price, u, v, outward, inward in rows:
        assert price == 2 and u in CREW and u not in result
        assert 0 <= outward < 3 and roster[u][0][outward] == v
        assert 3 <= inward < 6 and roster[v][1][inward - 3] == u
        result[u] = outward
    assert set(result) == set(CREW)
    return result


def clear(words, opening, stock, roster, out):
    closing = opening.copy()
    sent, received, exterior = Counter(), Counter(), Counter()
    for name, raw in words.items():
        u = int(name)
        for tag in bytes.fromhex(raw):
            if tag < 3:
                assert u in closing and tag == closing[u] and stock[u] > 1
                sent[u, roster[u][0][tag]] += 1
                stock[u] -= 1
                closing[u] = (tag + 1) % 3
            else:
                assert tag < 6
                v = roster[u][1][tag - 3]
                received[v, u] += 1
                if u in stock:
                    stock[u] += 1
                else:
                    assert u in out
                    exterior[u] += 1
    assert sent == received and set(stock) == set(CREW) and set(stock.values()) == {1}
    return closing, sent, exterior


def check(data, original):
    roster = {int(u): r for u, r in data["roster"].items()}
    exits = {v for u in CREW for v in roster[u][0]} - set(CREW)
    assert len(exits) == 9 and set(roster) == set(CREW) | exits
    assert all(u in roster[v][0] for u in CREW for v in roster[u][0])
    boundary = Counter()
    for u in CREW:
        assert 3 * TURNS[u] - sum(TURNS.get(v, 0) for v in roster[u][0]) == DOSE * (
            u == B
        )
        for v in roster[u][0]:
            if v in exits:
                boundary[v] += TURNS[u]
    assert boundary[N] == 2584 and boundary[K] == 147 and sum(boundary.values()) == DOSE
    h = BOTH | {v: DOSE * int(v in (N, K)) for v in exits}
    assert all(3 * h[u] == sum(h[v] for v in roster[u][0]) for u in CREW)
    assert h[B] == boundary[N] + boundary[K] == 2731
    # These are the seeded residents of the original resting-work apparatus.
    original_open = original["tests"]["flight"][""]["first"]
    occupied = {u for u in CREW if original_open.get(str(u), (0, 0))[0] == 1}
    assert occupied == {32674315, 32674318, 32674325}
    assert sorted(data["fill"]) == sorted(set(CREW) - occupied)
    small = data["singles"]
    blank_hands = hands(small["blank"]["start"], roster)
    assert set(small) == {"blank", "flight", "local"}
    raw_readings = {}
    for name, (kind, arm) in {
        "blank": ("flight", ""),
        "flight": ("flight", "B"),
        "local": ("local", "B"),
    }.items():
        trial = small[name]
        assert trial["capture"] == original["tests"][kind][arm]["capture"]
        start = hands(trial["start"], roster)
        assert start == blank_hands
        stock = {u: 1 + int(arm == "B" and u == B) for u in CREW}
        end, _, out = clear(trial["paid"], start, stock, roster, exits)
        assert end == hands(trial["final"], roster)
        correction = 0
        for u in CREW:
            phi = [0]
            for v in roster[u][0]:
                phi.append(phi[-1] + h[u] - h[v])
            assert phi[-1] == 0
            correction += phi[end[u]] - phi[start[u]]
        raw = out[N] + out[K]
        assert raw * DOSE + correction == h[B] * bool(arm)
        raw_readings[name] = (out[N], out[K], correction)
    assert small["blank"]["paid"] == {}
    assert small["flight"]["paid"] == small["local"]["paid"]
    warm, _, _ = clear(data["warm"], blank_hands, dict.fromkeys(CREW, 4), roster, exits)
    assert warm == hands(data["before"], roster)
    assert data["admission"] == [B, len(bytes.fromhex(data["warm"][str(B)])), DOSE]
    final, sent, out = clear(
        data["paid"], warm, {u: 1 + DOSE * (u == B) for u in CREW}, roster, exits
    )
    assert final == warm == hands(data["final"], roster)
    assert all(sent[u, v] == TURNS[u] for u in CREW for v in roster[u][0])
    assert out == boundary
    assert Fraction(out[N], DOSE) < Fraction(1, 2) < Fraction(out[N] + out[K], DOSE)
    assert raw_readings == {
        "blank": (0, 0, 0),
        "flight": (1, 0, -2690),
        "local": (1, 0, -2690),
    }
    other = DOSE - h[B]
    assert Fraction(h[B], DOSE) - Fraction(1, 2) == Fraction(41, 10842)
    assert h[B] + other * Fraction(-41, 5380) == Fraction(DOSE, 2)
    return raw_readings


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = load(HERE / "books.json.gz")
    original = load(HERE.parents[2] / "reset.json.gz")
    assert set(rows) == {f"{w}/{p}/{s}" for w, p, s in product((3, 5), (0, 1), (0, 1))}
    for p, s in product((0, 1), (0, 1)):
        narrow = rows[f"3/{p}/{s}"]
        assert narrow == rows[f"5/{p}/{s}"]
        raw = check(narrow, original[p])
        if (p, s) == (0, 0):
            print(
                "Single trials (N receipts, K receipts, door correction numerator):",
                raw,
            )
    print("Measured 2584 + 147 = 2731 of 5421 payments; excess over half = 41/10842.")
    print(
        "All nine full-turn counts, captures, direct refills and blanks reproduced at both widths."
    )


if __name__ == "__main__":
    main()
