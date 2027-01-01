"""At W, erase readings from B. Look seven retained entries beyond each D receipt."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "selection.py"))
H, C = S["H"], S["C"]
U, B, W, D, E = range(5)


def decide(word, inlets):
    # Keep only issues and incoming payments from D. Read one entry at a time.
    dates = []
    k = 0
    for z in word:
        if z >= 3 and inlets[z - 3] != D:
            continue
        k += 1
        if z >= 3:
            if k - 7 in dates:
                return D, k
            dates.append(k)
        if len(dates) >= 3 and k >= dates[2] + 7:
            return U, k
    raise AssertionError("No decision before the end of the book")


def all_orders():
    cases = Counter()
    for ext in (U, D):
        sites = [2, 1, 4, 3, 5 if ext == U else 6]
        for a, b, w in product((False, True), repeat=3):
            doors = [
                [B, E if ext == U else 5, 5],
                [U, W, 5],
                [B, D, 5],
                [W, E if ext == D else 5, 5],
                [ext, 5, 5],
            ]
            for j, swap in ((ext, a), (B, b), (W, w)):
                if swap:
                    doors[j].reverse()
            peers = [[i for i, line in enumerate(doors) if j in line] for j in range(5)]
            chart = doors, peers, ext
            for last in S["allowed"](doors):
                books, _ = S["replay"](sites, chart, last, W, 27)
                prediction, date = decide(books[W], peers[W])
                assert prediction == ext and date <= 37
                cases[date] += 1
    assert sum(cases.values()) == 2304 and max(cases) == 37
    print("All cyclic orders and last doors", sorted(cases.items()))


def split_control(row, chart):
    # Changing the split outside the old promise. These are replay deductions.
    w = row["sites"][W]
    ext = chart[2]
    total, at_d, at_u, dose = {5: (34, 18, 15, 20), 76: (29, 16, 13, 10)}[w]
    u = at_d if ext == D else at_u
    _, h, lane = C["replay"](row["sites"], chart, row["first"], [1] * 5, 0)
    assert lane == 0
    out = []
    for price in (0, dose):
        logs, _ = H["service"](
            row, chart, h, 1, price, allocation=[u, 0, 0, total - u, 0]
        )
        assert sum(x >= 3 for x in logs[U][:12]) == (3 if ext == U else 2)
        out.append(logs[B:D])
    return out


def cheaper(row, chart, history):
    return [
        [S["replay"](row["sites"], chart, last, W, n)[0][W] for last in history]
        for n in range(1, 27)
    ]


def main():
    all_orders()
    counts = Counter()
    contrasts = {}
    smaller = {}
    for row, chart, far, near in S["records"]():
        w = row["sites"][W]
        ext = chart[2]
        key = (w, row["priority"])
        if w in (5, 76):
            contrasts.setdefault(key, {})[ext] = split_control(row, chart)
        for sample in (far, near):
            history = S["prior"](row, chart, sample)
            seen = set()
            if w == 5 and sample == far:
                smaller.setdefault(key, {})[ext] = cheaper(row, chart, history)
            for k, j, n, raw in sample["trials"]:
                if n == 1:
                    continue
                assert j == W and (k, n) not in seen
                seen.add((k, n))
                books, _ = S["replay"](row["sites"], chart, history[k], W, n)
                assert [x.hex() for x in books] == raw
                if n == 26:
                    assert k == 34 and w == 5 and sample == far
                    assert books[W] == smaller[key][ext][25][34]
                    continue
                assert n == 27
                predicted, t = decide(books[W], chart[1][W])
                assert predicted == ext and t <= 37
                counts[len(history), t] += 1
            expected = {(k, 27) for k in range(len(history))}
            if w == 5 and sample == far:
                expected.add((34, 26))
            assert seen == expected
    assert len(contrasts) == 4 and len(smaller) == 2
    for match in contrasts.values():
        assert match[U] == match[D]
    for match in smaller.values():
        for x, y in zip(match[U], match[D], strict=True):
            assert any(not H["separate"](u, d) for u in x for d in y)
        assert match[D][25][34].startswith(match[U][25][34])
    assert sum(counts.values()) == 4608 and max(k for _, k in counts) == 37
    print("Native decisions by tour length and retained entry", sorted(counts.items()))
    print(
        "Four funding counterexamples. All 26 smaller positive prices fail on fresh W books."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
