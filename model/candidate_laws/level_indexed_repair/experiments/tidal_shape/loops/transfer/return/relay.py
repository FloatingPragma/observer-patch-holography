"""Use only incoming records to recover five local waits along one closed route."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "wait.py"))
R = W["R"]
T = R["T"]
S = R["S"]


def predict(u, row, ordinary, reversed_book, g):
    first = [v for inc, v in ordinary if inc]
    second = [v for inc, v in reversed_book if inc]
    start, _, stock, hand = row["start"][str(u)]
    doors, order = row["roster"][str(u)]
    assert stock == 1
    rotation = doors[hand:] + doors[:hand]
    dates = W["decode"](first, second, start, order)
    counts, bound = W["all_exits"](dates, g, ordinary, start, rotation)
    assert (counts, bound) == W["all_exits"](dates, g, reversed_book, start, rotation)

    def wait(src, dest, n, out=None):
        k = [i for i, payer in enumerate(first, start + 1) if payer == src][n - 1]
        p = start + 3 * ((out or n) - 1) + rotation.index(dest) + 1 - g
        assert k > start + bound and k <= p
        # Each named arrival is a singleton, so its receipt index and
        # the number of later receipts through dispatch are stable.
        assert dates[k] == k and dates[k - 1] < k
        return dates[p] - k

    return sum(counts.values()), wait


def check():
    old = T["read"](HERE / "returns.json.gz")[S["A"]]
    control = T["read"](HERE / "relay.json.gz")
    row = T["read"](HERE.parents[1] / "source.json.gz")[S["A"]]
    for label in ("1-31-50", "1-50-31"):
        answer = {}
        for u in (12, 27, 46):
            doors, order = row["roster"][str(u)]
            normal = S["answer"](
                u, bytes.fromhex(old[label]["words"][str(u)]), {u: (doors, order)}
            )
            other = S["answer"](
                u, bytes.fromhex(control[label][str(u)]), {u: (doors, order[::-1])}
            )
            _, answer[u] = predict(u, row, normal, other, 6 if u == 46 else 7)
        waits = (
            answer[12](5, 27, 38),
            answer[27](12, 46, 38, 37),
            answer[46](27, 27, 37),
            answer[27](46, 12, 37, 38),
            answer[12](27, 5, 38),
        )
        print(label, waits)
        assert waits == (0, 1, 2 if label == "1-31-50" else 1, 0, 0)
    cases = list(T["cases"]())
    total = unique = 0
    for shift in (0, 1, 2):
        for arm in "ABC":
            (w, row), (r, _) = [
                (w, row) for a, h, _, w, row in cases if h == shift and a == arm
            ]
            count, _ = predict(27, row, w[27], r[27], 7)
            total += count
            if arm != "C":
                unique += count
    assert (total, unique) == (306, 201)
    print("27, across all pairs", total, "excluding C", unique)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
