"""Identify finite differences of cyclic payment counts or prove none exist."""

from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path


read = run_path(str(Path(__file__).resolve().with_name("read.py")))


def parity(x):
    lane = sum(x) % 3
    assert lane < 2
    return lane


@cache
def neighbours(x):
    return tuple(read["add"](x, step, 1 - 2 * parity(x)) for step in read["lab"]["STEPS"])


def height(x):
    return 3 * x[0] - x[1]


def norm(x):
    a, b = x
    return a * a - a * b + b * b


def reduced(counts):
    return {x: n for x, n in counts.items() if n}


def turns(residual):
    """Solve (adjacency - 3 I) k = residual with finite support over the integers."""
    if not residual:
        return {}
    m = max(max(abs(height(x)), abs(height(x[::-1]))) for x in residual)
    extent = range(-(m // 2), m // 2 + 1)
    sites = [(a, b) for a in extent for b in extent if (a + b) % 3 != 2]
    k = Counter()
    check = Counter()
    for x in sorted(sites, key=height, reverse=True):
        y = max(neighbours(x), key=height)
        val = residual.get(y, 0) + 3 * k[y]
        for z in neighbours(y):
            if z != x:
                assert height(z) > height(x)
                val -= k[z]
        if val:
            k[x] = val
            check[x] -= 3 * val
            for z in neighbours(x):
                check[z] += val
    return dict(k) if residual == reduced(check) else None


def last(word):
    for i in reversed(range(len(word))):
        if word[i] < 3:
            return (word[i] + 1) % 3, len(word) - i - 1
    raise ValueError("unreadable next side")


def calibrate(books):
    readings = {x: last(word) for x, word in books.items()}
    votes = defaultdict(Counter)

    def stripe(x):
        return parity(x), x[1] % 2

    for x, state in readings.items():
        votes[stripe(x)][state] += 1
    background = {}
    for group, c in votes.items():
        ranked = c.most_common()
        if len(ranked) > 1 and ranked[0][1] == ranked[1][1]:
            raise ValueError("tied calibration")
        background[group] = ranked[0][0]
    return readings, background


def differences(books):
    """No other opening, source, service counter or launch design."""
    readings, background = calibrate(books)
    q, residual = Counter(), Counter()
    for x, (door, count) in readings.items():
        h, n = background[parity(x), x[1] % 2]
        sign = (door - h + 1) % 3 - 1
        residual[x] += count - n + sign
        if sign:
            q[x] = sign
            y = neighbours(x)[h if sign > 0 else door]
            residual[y] -= sign
    return q, reduced(residual)


def reconstruct(books):
    q, residual = differences(books)
    k = turns(residual)
    if k is None:
        return None
    result = reduced({x: q[x] + 3 * k.get(x, 0) for x in set(q) | set(k)})
    weighted = sum(q.values()) + sum(norm(x) * n for x, n in residual.items())
    assert sum(result.values()) == weighted
    return result


def audit():
    stats = Counter()
    for design, records in read["trials"]():
        level, rot, _, mode, setting = design
        partial = setting.startswith(("stock", "side"))
        if partial and level != 202:
            continue
        words = read["local_books"](design, records)
        for t in ((4,) if partial else (4, 8)):
            books = {x: word[:sum(map(int, marks[:t]))]
                     for (x, word), (_, marks) in zip(words.items(), records, strict=True)}
            result = reconstruct(books)
            if partial:
                assert result is None, (design, result)
                stats["rejected"] += 1
                continue
            frames = read["theory"]["frames"](mode, setting, t)
            expected = frames[t] | frames[t + 1]
            assert expected.keys() <= words.keys(), (design, t, expected)
            assert result == expected, (design, t, result, expected)
            signed = [sum(n for x, n in result.items() if parity(x) == lane) for lane in (0, 1)]
            assert signed[0] == signed[1]
            if setting.startswith("meet"):
                stats["separate" if result else "cancelled"] += 1
            elif setting == "blank":
                stats["blank"] += 1
            else:
                stats["positive" if signed[0] > 0 else "negative"] += 1
    return stats


if __name__ == "__main__":
    print(audit())
