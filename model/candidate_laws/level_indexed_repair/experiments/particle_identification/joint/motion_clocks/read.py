"""Reconstruct emitter identity, pilot correspondence and two local arrival intervals."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LIB = runpy.run_path(str(HERE.parents[1] / "joint/recurring_charge/read.py"))
read_books = LIB["read_books"]


def dates(events, kind, partner):
    n = 0
    answer = []
    for direction, peer, tag in events:
        n += direction == "in"
        if (direction, peer) == (kind, partner):
            answer.append((n, tag))
    return answer


def listen(tape, slots, pilot, science):
    """Read only this listener's compact book and incoming contact names."""
    beats = 0
    seen = []
    for c in bytes.fromhex(tape):
        assert 3 <= c % 8 <= 5
        who = slots[c % 8 - 3]
        if who == pilot:
            assert c // 8 == 0
            beats += 1
        else:
            assert who == science
            seen.append((beats, c // 8))
    assert beats == 12
    return seen


def main():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        data = json.load(f)
    d, hl, left, p, right, hr = data["ring"]
    x, clock = data["source"], data["clock"]
    k1, k2 = data["authors"]
    assert (x, p, left, right) == (32670726, 33360896, 33363969, 32674305)
    assert len(data["arms"]) == len(data["rosters"]) == 2
    menus = Counter()
    marked = 0
    for trials, roster in zip(data["arms"], data["rosters"], strict=True):
        equality = {}
        tags = {}
        calibration = []
        settings = set()
        for row in trials:
            slow = tuple(row["slow"])
            bits = tuple(row["bits"])
            live = row["science"]
            entry = row["data"]
            raw = entry["words"]
            assert (slow, bits, live) not in settings
            settings.add((slow, bits, live))
            local, paid = read_books(raw, roster)
            assert all(dest // 2 % 257 != 139 for _, dest, _ in paid)
            # P has a separate clock input. Each numbered intake is followed by
            # one issue to each listener on that same P credit.
            ticks = list(range(1, 13))
            assert dates(local[p], "in", clock) == [(n, 0) for n in ticks]
            assert len([v for v in local[p] if v[0] == "in"]) == 12
            for observer, relay in ((left, hl), (right, hr)):
                assert dates(local[p], "out", observer) == [(n, 0) for n in ticks]
                assert paid[p, observer, 0] == 12
            answers = [
                listen(raw[str(obs)], roster[str(obs)][1], p, h)
                for obs, h in ((left, hl), (right, hr))
            ]
            if not live:
                assert x not in local and answers == [[], []]
                calibration.append((local[left], local[right], local[p]))
                continue
            first = bits[0] | bits[1]
            second = first | bits[2]
            assert dates(local[x], "out", d) == [(1, first), (3, second)]
            assert [u for way, u, _ in local[x] if way == "in"] == [k1, d, k2, d]
            assert [t for _, t in dates(local[d], "in", x)] == [first, second]
            assert equality.setdefault(bits, local[x]) == local[x]
            assert entry["late"] == [[0], [0]]
            for i, (listener, relay) in enumerate(((left, hl), (right, hr))):
                assert [t for _, t in dates(local[d], "out", relay)] == [first, second]
                assert [t for _, t in dates(local[relay], "in", d)] == [first, second]
                assert [t for _, t in dates(local[relay], "out", listener)] == [
                    first,
                    second,
                ]
                assert entry["early"][i] == [0, 0, 8 if slow[i] else 0]
                assert answers[i] == [(2, first), (5 + 4 * slow[i], second)]
                assert dates(local[listener], "in", relay) == [
                    (3, first),
                    (7 + 4 * slow[i], second),
                ]
            movements = tuple(a[1][0] - a[0][0] for a in answers)
            menus[(slow, movements)] += 1
            # Native transfers with all labels suppressed are a held control.
            undecorated = {
                k: bytes(b % 8 for b in bytes.fromhex(v)) for k, v in raw.items()
            }
            assert tags.setdefault(slow, undecorated) == undecorated
            marked += first != second
        assert (
            len(settings) == 16
            and len(calibration) == 4
            and all(v == calibration[0] for v in calibration)
        )
    # Two ideal between-anchor trajectories reproduce the two nonzero receiver
    # interval tables if only the times and pulse identities are disclosed.
    for x2, observed in ((7, (7, 3)), (3, (3, 7))):
        first = [Fraction(-5, 2) + abs(5 - a) for a in (0, 10)]
        second = [Fraction(5, 2) + abs(x2 - a) for a in (0, 10)]
        assert first == [Fraction(5, 2)] * 2
        assert tuple(y - x for x, y in zip(first, second, strict=True)) == observed
        assert abs(x2 - 5) == abs(observed[0] - observed[1]) / 2
    assert marked == 16 and menus == {
        ((a, b), (3 + 4 * a, 3 + 4 * b)): 6 for a in (0, 1) for b in (0, 1)
    }
    print(
        "At fixed X, two actual X→D payouts on X credits 1 and 3 reach both listeners. P credits 1–12 calibrate one-for-one."
    )
    print(
        "Intervals (left,right) in pilot beats: fast/fast (3,3), slow/fast (7,3), fast/slow (3,7), slow/slow (7,7)."
    )
    print(
        "24 two-emission exposures include 8 unmarked controls. Eight pilot-only blanks return matched clocks."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
