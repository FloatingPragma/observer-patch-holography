"""Open the withheld books after checking the forecast digest."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
if __package__:
    from .panels import archive, panels, settings
else:
    sys.path.insert(0, str(HERE))
    from panels import archive, panels, settings


def frozen(name, expected):
    data = gzip.decompress((HERE / name).read_bytes())
    assert sha256(data).hexdigest() == expected
    return json.loads(data)


def receipts(site, sender):
    """Read the actual intake made by each payment from sender."""
    other = sorted(set(site["priority"]) - {sender})
    counts = Counter()
    groups = []
    signals = []
    credit = 0
    open_group = False
    for byte in bytes.fromhex(site["words"]):
        op = byte % 8
        if op < 3:
            open_group = False
            continue
        if not open_group:
            groups.append((counts.copy(), set()))
            open_group = True
        h = site["priority"][op - 3]
        credit += 1
        counts[h] += 1
        assert h not in groups[-1][1]
        groups[-1][1].add(h)
        if h == sender:
            signals.append((credit, len(groups), byte // 8))
    answers = []
    for c, k, payload in signals:
        prefix, payers = groups[k - 1]
        answers.append((c, k, payload, [[prefix[h], h in payers] for h in other]))
    return answers


def reveal(sites, panel):
    sender, left, right = panel
    source = sites[sender]
    books = {h: receipts(sites[h], sender) for h in (left, right)}
    counts = Counter()
    paid = {}
    seen = False
    n = 0
    for w in bytes.fromhex(source["words"]):
        if w % 8 >= 3:
            seen = True
            paid = {}
            n = 0
            continue
        h = source["near"][w % 8]
        counts[h] += 1
        if h in books:
            stamp = books[h][counts[h] - 1]
            assert stamp[2] == w // 8
            if seen and n < 3:
                paid[h] = stamp
                if len(paid) == 2:
                    yield (*paid[left][:2], counts[right]), paid[right][3]
        if seen:
            n += 1
    assert all(len(books[h]) == counts[h] for h in books)


def complete(row):
    return row is not None and None not in row


def through(answer):
    return [n + present for n, present in answer]


def controls(signals, i, counts):
    a, first = signals[0]
    b, second = signals[1]
    x, actual = signals[i]
    flags = [present for _, present in actual]
    counts["both_miss"] += int(not all(flags))
    counts["neither_miss"] += int(any(flags))
    counts["repeat_miss"] += int(flags != [present for _, present in second])
    for name, u, v, t in zip(
        ["credit", "intake", "serial", "pulse"], (*a, 0), (*b, 1), (*x, i), strict=True
    ):
        assert u < v < t
        miss = any(
            (w - r) * (v - u) != (s - r) * (t - u)
            for r, s, w in zip(through(first), through(second), through(actual), strict=True)
        )
        counts[name + "_miss"] += int(miss)
    if i + 1 < len(signals):
        counts["has_next"] += 1
        counts["next_tie"] += int(actual == signals[i + 1][1])


def grade(sites, panel, prediction, same):
    signals = list(reveal(sites, panel))
    stats = Counter(panels=1, tests=max(len(signals) - 2, 0))
    if len(signals) < 3:
        assert prediction == {"insufficient": len(signals)}
        stats["short"] += 1
        return stats
    assert set(prediction) == {"forward", "signed", "control"}
    for mode, rows in prediction.items():
        if rows is None:
            stats[mode + "_unaligned"] += 1
            rows = [None] * stats["tests"]
        assert len(rows) == stats["tests"]
        for i, row in enumerate(rows, 2):
            x, actual = signals[i]
            if row is not None:
                for p, q in zip(row, actual, strict=True):
                    if p is not None:
                        stats[mode + "_parts"] += 1
                        stats[mode + "_errors"] += int(p != q)
            if complete(row):
                stats[mode] += 1
                if mode == "signed":
                    controls(signals, i, stats)
                    stats["mixed"] += int(actual[0][1] != actual[1][1])
            if mode == "signed":
                same[panel[0], panel[2], x[2]].append((row, actual))
    return stats


def evaluate():
    records = frozen("books.json.gz", "3f627b3d7082a24c4b45e8ff81418bfda8d15074234f24ae11ad57191fb37c91")
    predictions = frozen("forecast.json.gz", "fcf605657614ee4d463b9cd8de316ac0a64e6ddd4f10a8c55309a242e4d96e0f")
    total = Counter()
    levels = defaultdict(Counter)
    stocks = defaultdict(Counter)
    previous = None
    for params, book, sites, batch in zip(settings(), records, archive(), predictions, strict=True):
        assert book["law"] == "level_indexed_repair/0.1"
        assert book["settings"] == params
        stats = Counter(entries=book["entries"])
        same = defaultdict(list)
        roles = list(panels({h: r["near"] for h, r in sites.items()}))
        assert len(roles) == 8
        for panel, result in zip(roles, batch, strict=True):
            stats.update(grade(sites, panel, result, same))
        for pair in same.values():
            if len(pair) == 2:
                stats["triple"] += 1
                (a, u), (b, v) = pair
                assert u == v
                if complete(a) and complete(b):
                    stats["triple_called"] += 1
                    stats["triple_disagree"] += int(a != b)
            else:
                assert len(pair) == 1
        if params["reverse_priority"]:
            assert batch == previous
        previous = batch
        total.update(stats)
        levels[params["level"]].update(stats)
        stocks[params["stock"]].update(stats)
    return dict(total=total, levels=levels, stocks=stocks)


if __name__ == "__main__":
    print(json.dumps(evaluate(), sort_keys=True, indent=2))
