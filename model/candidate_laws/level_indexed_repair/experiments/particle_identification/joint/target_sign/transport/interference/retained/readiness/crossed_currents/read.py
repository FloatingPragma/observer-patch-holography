"""Decode crossed outlet currents, then test every scalar weighting at once."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE.parent / "read.py"))
load, energy, read_books, meter, signed = (
    p[k] for k in ("load", "energy_sign", "read_books", "meter", "signed")
)
T, A, B, RECEIVER = (p[k] for k in ("T", "A", "B", "RECEIVER"))
doses = (0, 1, 2, 3, 6, 9)
signs = (-1, 0, 1)


def read(shot, roster, donor, n, sign, h, coeffs, offsets):
    assert len(shot["events"]) == n
    outlets = roster[str(T)][0]
    seen = Counter()
    for j, frame in enumerate(shot["events"]):
        labels, bilateral = read_books(frame, roster)
        # The three receiver clocks count only T's payments. The donor may be
        # one of the receiving homes and its own spent work is kept separate.
        target_events = labels[T]
        end = outlets[(h + j) % 3]
        assert target_events == [("in", donor, 0), ("out", end, 0)]
        expected = Counter((donor, v, 0) for v in roster[str(donor)][0])
        expected[T, end, 0] += 1
        assert bilateral == expected
        for v in outlets:
            arrivals = [
                payer
                for direction, payer, tag in labels.get(v, ())
                if direction == "in" and payer == T
            ]
            seen[v] += len(arrivals)
    assert energy(shot["end"], roster, coeffs, offsets) == (
        1,
        (h + n) % 3,
        signed(sign + n),
    )
    assert sum(seen.values()) == n
    return tuple(seen[v] for v in outlets)


def centered(grid, dose_scale, i):
    field = {(q, e): grid[q, dose_scale * (2 + e)][i] for q in signs for e in signs}
    return {
        (q, e): field[q, e] - field[q, 0] - field[0, e] + field[0, 0]
        for q in (-1, 1)
        for e in (-1, 1)
    }


def reversal(data, parent, calibration):
    driver = p["D"]
    scans = 0
    shared = {}
    for shell, old in zip(data, parent, strict=True):
        roster = old["roster"]
        coeffs, offsets = meter(
            roster, calibration["support"], calibration["reporters"]
        )
        for role in ("live", "direct"):
            for q in signs:
                start = old["cases"][f"{role}/{q}/3"]["cuts"][0]
                stock, h, charge = energy(start, roster, coeffs, offsets)
                assert stock == 1 and charge == q
                cases = shell[f"{role}/{q}"]
                assert set(cases) == {"".join(x) for x in product("AB", repeat=6)}
                currents = set()
                for word, shot in cases.items():
                    currents.add(word.count("A") - word.count("B"))
                    pages = []
                    assert len(shot["events"]) == 6
                    for i, (source, event) in enumerate(
                        zip(word, shot["events"], strict=True)
                    ):
                        u = A if source == "A" else B
                        v = roster[str(T)][0][(h + i) % 3]
                        local, paid = read_books(event, roster)
                        expected = Counter(
                            (s, dst, 0)
                            for s in (u, driver)
                            for dst in roster[str(s)][0]
                        )
                        expected[T, v, 0] += 1
                        assert paid == expected
                        assert local[T] == [("in", u, 0), ("out", v, 0)]
                        pages.append(bytes.fromhex(event[str(RECEIVER)]))
                    _, closing = read_books(shot["close"], roster)
                    assert closing == {
                        (driver, dst, 0): 1 for dst in roster[str(driver)][0]
                    }
                    pages.append(bytes.fromhex(shot["close"][str(RECEIVER)]))
                    assert energy(shot["end"], roster, coeffs, offsets) == (stock, h, q)
                    # Give O the concatenated book, not the six slot boundaries.
                    stream = b"".join(pages)
                    signs_seen = []
                    for mark in stream:
                        assert 3 <= mark < 6
                        issuer = roster[str(RECEIVER)][1][mark - 3]
                        if issuer == driver:
                            signs_seen.append(0)
                        else:
                            assert issuer == T and signs_seen
                            signs_seen[-1] += 1
                    assert len(signs_seen) == 7 and signs_seen.pop() == 0
                    bright = tuple(i for i, n in enumerate(signs_seen, 1) if n)
                    assert sum(signs_seen) == 2
                    assert bright == {-1: (1, 4), 0: (3, 6), 1: (2, 5)}[q]
                    assert (
                        shared.setdefault((role, q, tuple(roster[str(RECEIVER)][1])), stream)
                        == stream
                    )
                    scans += 1
                assert currents == {-6, -4, -2, 0, 2, 4, 6}
    assert scans == 768
    print(
        "768 sign-preserving reversals. O resolved each target in two pilot slots; every incident polarity gave the same local page."
    )


def run():
    old = load(HERE.parent / "books.json.gz")
    fresh = load(HERE / "books.json.gz")
    calibration = load(p["PI"] / "joint/recurring_charge/books.json.gz")
    total = 0
    common = None
    for mount, arms in zip(old, fresh, strict=True):
        roster = mount["roster"]
        coeffs, offsets = meter(
            roster, calibration["support"], calibration["reporters"]
        )
        assert roster[str(T)][0] == [A, RECEIVER, B] and offsets[T] == [0, 1, 2]
        assert [coeffs.get(u, 0) for u in (T, A, RECEIVER, B)] == [1, 0, 0, 0]
        for role in ("live", "direct"):
            for donor in (A, B):
                grid = {}
                for q in signs:
                    parent = mount["cases"][f"{role}/{q}/3"]["cuts"][0]
                    work, h, sign = energy(parent, roster, coeffs, offsets)
                    assert (work, sign) == (1, q)
                    trials = arms[f"{role}/{q}/{donor}"]
                    assert set(map(int, trials)) == set(doses)
                    for n in doses:
                        grid[q, n] = read(
                            trials[str(n)], roster, donor, n, q, h, coeffs, offsets
                        )
                        total += 1
                if common is None:
                    common = grid
                assert grid == common
    assert total == 144
    # A linear identity in each channel applies to every fixed real combination.
    for i, expected in enumerate((Fraction(-1, 4), Fraction(1, 4), 0)):
        d = centered(common, 1, i)
        assert d[1, 1] + d[-1, -1] == d[1, -1] == d[-1, 1]
        odd_odd = sum(Fraction(q * e * v, 4) for (q, e), v in d.items())
        assert odd_odd == expected
        assert set(centered(common, 3, i).values()) == {0}
        print(
            (A, RECEIVER, B)[i],
            "single-spacing corners",
            [d[-1, -1], d[-1, 1], d[1, -1], d[1, 1]],
            "odd average",
            odd_odd,
        )
    for q in signs:
        assert [common[q, n] for n in (3, 6, 9)] == [(1, 1, 1), (2, 2, 2), (3, 3, 3)]
    print("144 mounted exposures. All charge-preserving crossed currents vanish.")
    reversal(load(HERE / "reversals.json.gz"), old, calibration)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
