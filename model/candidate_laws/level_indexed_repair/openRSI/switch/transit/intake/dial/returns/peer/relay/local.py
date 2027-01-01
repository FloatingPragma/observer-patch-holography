"""Predict the two reports from two local questions about payment order."""

from collections import Counter
from pathlib import Path
from runpy import run_path

D = run_path(str(Path(__file__).resolve().parent / "trials.py"))


def receives_first(w, r, u, n, peer):
    credit = r["start"][str(u)][0]
    book = w[u]
    at = [i for i, (inc, _) in enumerate(book) if inc][n - credit - 1]
    arrival = book.index((1, peer), at + 1)
    departure = book.index((0, 215), at + 1)
    return arrival < departure


def read(w, r, pair):
    _, z = D["arrival"](w, r, 264, 215, 14)
    _, k = D["arrival"](w, r, 131, 170, 57)
    p = receives_first(w, r, 170, 43, 131)
    q = receives_first(w, r, 264, 14, 215)
    observed = pair["264"][z - 5] >= 57, pair["131"][k - 24] >= z
    return (p, q), observed, k, z


def main():
    for size, turn in [(2, False), (3, False), (4, False), (5, False), (5, True)]:
        rows = Counter()
        same_stops = {}
        for key, w, r, pair in D["trials"](size, turn):
            forecast, actual, k, z = read(w, r, pair)
            assert forecast == actual, key
            rows[actual] += 1
            if size == 2 and k == 58 and z == 16:
                same_stops[key] = actual
        if size == 2:
            equal = [same_stops["C/" + i] for i in ("46-50", "12-31")]
            opposite = [same_stops["C/" + i] for i in ("0-12", "0-50")]
            assert equal == [(False, False), (True, True)]
            assert opposite == [(True, False), (False, True)]
            for i in (0, 1):
                assert sorted(a[i] for a in equal) == sorted(a[i] for a in opposite)
            assert [1 + sum(a) for a in equal + opposite] == [1, 3, 2, 2]
        assert sum(rows.values()) == {2: 198, 3: 660, 4: 1485, 5: 321}[size]
        print(size, turn, rows, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
