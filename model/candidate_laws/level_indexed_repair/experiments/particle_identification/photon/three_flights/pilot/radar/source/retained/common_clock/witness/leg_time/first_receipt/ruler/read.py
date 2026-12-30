"""Read reciprocal purchases on the clocked source and predict held return dates."""

from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parents[1] / "read.py"))
load = OLD["load"]
F, R, B = 62737, 62742, 62832


def square(row, dose, u, v):
    sites = row["sites"]
    i, j = sites.index(u), sites.index(v)
    assert v in row["peers"][i] and u in row["peers"][j]
    shots = row["shots"][str(dose)]
    a, b = shots[str(u)], shots[str(v)]
    return Q(sum(a[i]) + sum(b[j]) - sum(a[j]) - sum(b[i]), 3 * dose)


def bounds(row, dose, path):
    pairs = [OLD["root"](square(row, dose, u, v)) for u, v in pairwise(path)]
    return tuple(map(sum, zip(*pairs, strict=True)))


def contrast(fast, slow):
    return slow[0] - fast[1], slow[1] - fast[0]


def slope(ticks, length):
    assert length[1] >= length[0] > 0 and ticks > 0
    return ticks / length[1], ticks / length[0]


def times():
    records = load(HERE / "reports.json.gz")
    result = {}
    for key, raw in records.items():
        n, dense, late, sector, target = map(int, key.split("/"))
        if n != 256 or dense or late:
            continue
        words, _ = OLD["LOCAL"]["signed"](raw, False)
        book = words[1950]
        (launch,) = [i for i, (d, u, _) in enumerate(book) if (d, u) == ("out", 1947)]
        (close,) = [i for i, (d, u, _) in enumerate(book) if (d, u) == ("in", 1949)]
        result[sector, target] = sum(
            (d, u) == ("in", 1945) for d, u, _ in book[launch + 1 : close]
        )
    assert result == {(2, 1603): 19, (4, 1603): 23, (2, 189): 20, (4, 189): 24}
    return result


def compare():
    data = load(HERE / "purchases.json.gz")
    assert len(data) == 12
    all_times = times()
    originals = load(OLD["SOURCE"] / "joint_calibration/books.json.gz")
    for dose in (96, 384, 1536):
        for w in (12, 13):
            anchor = []
            for sector in (2, 4):
                row = data[f"original/{sector}/{w}"]
                p = row["route"]
                length = bounds(row, dose, p)
                if dose == 96:
                    bids = originals[f"{sector}/1/vacant"]["ruler"]
                    assert (
                        OLD["path_bounds"]({str(u): bids[f"{u}/96"] for u in p}, p)
                        == length
                    )
                anchor.append(length)
            original = slope(4, contrast(*anchor))
            print("original", w, dose, float(original[0]))
        for w in (2, 3):
            rows = {(s, t): data[f"{s}/{t}/{w}"] for s, t in all_times}
            for (s, t), row in rows.items():
                assert (len(row["route"]) - 1) == 2 * all_times[s, t]
            lengths = {
                key: bounds(row, dose, row["route"]) for key, row in rows.items()
            }
            trained = 2, 1603
            held = 4, 1603
            common = slope(
                all_times[held] - all_times[trained],
                contrast(lengths[trained], lengths[held]),
            )
            print("joint", w, dose, "slope", float(common[0]))
            for key, row in rows.items():
                opening = bounds(row, dose, [F, R, F, B, F])
                price = tuple(x * y for x, y in zip(opening, common, strict=True))
                predicted = contrast(lengths[trained], lengths[key])
                low, high = (
                    all_times[trained] + min(x * y for x in predicted for y in common),
                    all_times[trained] + max(x * y for x in predicted for y in common),
                )
                print(
                    key,
                    "squares",
                    square(row, dose, F, R),
                    square(row, dose, F, B),
                    "4 legs",
                    f"{float(price[0]):.9f}",
                    "date",
                    f"{float(low):.6f}",
                )
                if key[1] == 189:
                    assert (
                        all_times[key] - Q(17, 1000)
                        < low
                        <= high
                        < all_times[key] + Q(17, 1000)
                    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
