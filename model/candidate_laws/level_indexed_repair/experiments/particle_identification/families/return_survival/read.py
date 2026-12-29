"""Test return survival on every launch and verify the continuation after last sight."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROBE = HERE.parents[2] / "cut_variance/exterior/free_probe"
original = run_path(str(PROBE / "read.py"))
load, trace = original["load"], original["trace"]


def counts(hist):
    return [
        sum(n for visits, n in hist.items() if visits >= k)
        for k in range(1, max(hist) + 1)
    ]


def census(state, sink):
    # With one surplus every payer is determined by the previous receipt.
    # After each issue only that payer's next cyclic door changes.
    histogram = Counter()
    initial = bytearray(sink)
    doors = [()] * sink
    for u, r in state.items():
        initial[u] = r["hand"]
        doors[u] = r["near"]
    for launcher in state:
        hands = initial.copy()
        u, visits = launcher, 0
        while u != sink:
            side = hands[u]
            hands[u] = (side + 1) % 3
            u = doors[u][side]
            visits += u == 0
        histogram[visits] += 1
    return histogram


def whole():
    archive = load(PROBE / "exit_criterion/native.json.gz")
    raw = load(HERE / "whole0.json.gz")
    expected = {
        "0/1499": [25, 22, 22, 3],
        "0/1500": [35, 30, 30, 23, 12, 9, 4, 1],
        "0/1501": [37, 25, 23, 19, 8, 5],
        "1/1499": [155, 155, 150, 138, 138, 108],
        "1/1500": [8],
        "1/1501": [41, 26, 26, 2],
    }
    assert set(archive) == set(expected)
    for name, arm in archive.items():
        state = {int(u): r for u, r in arm["state"].items()}
        hist = census(state, arm["sink"])
        assert counts(hist) == expected[name]
        if name == "0/1499":
            assert set(map(int, raw)) == set(state)
            measured = Counter()
            for launcher, words in raw.items():
                route, _ = trace(state, words, int(launcher), arm["sink"])
                measured[sum(t["to"] == 0 for t in route)] += 1
            assert measured == hist
            _, second, third, fourth = counts(measured)
            assert second * fourth < third**2 and third**2 // second == 22
        print("Whole", name, counts(hist))


def bounded():
    archive = load(PROBE / "flights.json.gz")
    for seed, expected in [(1500, [180, 178]), (1501, [225, 11])]:
        data = original["archive"](seed)
        state = original["preparations"](data, "addition")[0]
        assert len(state) == 6426
        hist = census(state, data["sink"])
        assert counts(hist) == expected
        first, second = expected
        bound = Fraction(second**2, first)
        assert hist[3] == 0 and bound > 0
        print("Bounded 202", seed, expected, "minimum third-count equivalent", bound)
        if seed != 1500:
            continue
        tails = []
        for launcher, separation in [(2944, 2), (7, 162)]:
            words = archive[str(seed)]["addition"]["0"][str(launcher)]
            route, _ = trace(state, words, launcher, data["sink"])
            marks = []
            # Match the actual payload of each working ticket as well as its
            # dated issue and receipt. trace already checks it at both ends.
            for t in route:
                payer = t["ticket"][0]
                start = state[payer]["credit"] + state[payer]["debit"]
                j = t["issue"][0] - start - 1
                marks.append(bytes.fromhex(words[str(payer)])[j] >> 3)
            hits = [i for i, t in enumerate(route) if t["to"] == 0]
            assert len(hits) == 2 and hits[1] - hits[0] == separation
            assert [route[i]["receipt"][1] for i in hits] == [1911, 1912]
            tail = list(zip(route[hits[1] + 1 :], marks[hits[1] + 1 :], strict=True))
            assert len(tail) == 312 and tail[-1][0]["ticket"] == [6303, 2, 50]
            assert tail[-1][0]["receipt"] is None
            assert sum(t["receipt"] is not None for t, _ in tail) == 311
            tails.append(tail)
        assert tails[0] == tails[1]


def natural():
    archive = load(
        HERE.parents[1] / "joint/pair_line/return_scan/natural/books.json.gz"
    )
    for level, row in archive.items():
        walk = row["lastWalk"]
        for i, (payer, payee, issue, reply, _, credit) in enumerate(walk):
            if payee is None:
                assert i == len(walk) - 1 and reply is None
            else:
                assert walk[i + 1][0] == payee
                assert issue % 8 < 3 <= reply % 8 < 6 and issue >> 3 == reply >> 3
                assert credit > 0
        hits = sum(payee == "0" for _, payee, *_ in walk)
        assert hits == (3 if level == "2" else 0)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    whole()
    bounded()
    natural()
