"""Derive the required contrast at 52 for arbitrary waits on full signed prefixes."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "turns.py"))
R = T["RADAR"]


def history(prefix, roster, path):
    """At position i index the handling by the whole local past before receipt."""
    words = R["C"]["joined"](prefix, [])
    # 6 marks a new local grant. Previous funding is fixed within the opening.
    words[path[0]].append(6)
    turns, tickets = {}, {}
    for i, (a, b) in enumerate(pairwise(path), 1):
        words[a].append(roster[a][0].index(b))
        tickets[i - 1] = (a, b, words[a].count(words[a][-1]))
        if i + 1 < len(path):
            turns[i] = (a, b, path[i + 1], bytes(words[b]))
        words[b].append(3 + roster[b][1].index(a))

    def interval(start, end, from_issue=False, to_issue=False):
        flights = Counter(tickets[i] for i in range(start, end))
        return flights + Counter(
            turns[i] for i in range(start + from_issue, end + to_issue)
        )

    return interval


def split(path, reader):
    return [i for i, h in enumerate(path) if h == reader]


def transfer(bills, paths, launches, reader):
    first, second = [], []
    for u in launches:
        i, j, k = split(paths[u], reader)[:3]
        first.append(bills[u](i, j))
        second.append(bills[u](j, k))
    assert second[0] == second[1]
    return *first, second[0]


def verify(prefix, roster, paths):
    bills = {u: history(prefix, roster, p) for u, p in paths.items()}
    x81, x33, dx = transfer(bills, paths, (81, 33), 16)
    y33, y52, dy = transfer(bills, paths, (33, 52), 83)
    assert group(dx) == (2, 2) and group(dy) == (4, 4)

    scales, first, closing = {}, {}, {}
    for u, p in paths.items():
        start, i, j, k = split(p, 52)
        assert p[start + 1] == 35 and p[i - 1 : i + 2] == [35, 52, 33]
        assert p[j - 1] == 33 and p[k - 1] == 79
        opening = sum(op >= 3 for op in bytes.fromhex(prefix["52"]))
        assert opening == 34 and p[1 : i + 1].count(52) == (1 if u == 52 else 2)
        assert j > i and k > j
        scales[u] = bills[u](start, i, from_issue=True)
        assert scales[u][52, 35, 12] == 1
        if u in (52, 81):
            assert p[i : j + 1] == [52, 33, 52]
            first[u] = bills[u](i, j)
        if u in (52, 33):
            assert p[j - 1 : k + 2] == [33, 52, 79, 110, 79, 52, 35]
            closing[u] = bills[u](j, k, to_issue=True)
    assert scales[81] == scales[33] == scales[52] and group(scales[52]) == (24, 23)

    # Work with signed differences. Counter.__sub__ would silently clip deficits.
    def difference(a, b):
        d = a.copy()
        d.subtract(b)
        return {k: v for k, v in d.items() if v}

    a = difference(first[52], first[81])
    b = difference(closing[52], closing[33])
    assert len(a) == 2 and len(b) == 4
    assert all(len(k) == 4 and k[1] == 52 for k in (*a, *b))
    assert short(b, 3) == {}
    assert short(a, 1) == {} and len(short(a, 2)) == 2

    # Under transfer, x81=x33 and y33=y52. Add these zero differences.
    d = difference(
        x81 + y33 + first[52] + closing[52], x33 + y52 + first[81] + closing[33]
    )
    assert min(d.values()) > 0 and group(d) == (12, 12)
    assert dx <= Counter(d) and group(Counter(d) - dx) == (10, 10)
    print("Full signed histories: the contrast at 52 exceeds the reference at 16.")
    return a, b, d, scales[52], first, closing


def group(bill):
    return tuple(sum(n for k, n in bill.items() if len(k) == z) for z in (3, 4))


def short(diff, size):
    out = Counter()
    for (a, b, c, word), n in diff.items():
        out[a, b, c, word.replace(bytes([6]), b"")[-size:]] += n
    return {k: v for k, v in out.items() if v}


def check():
    for label, prefix, roster, _, _, paths in R["load"]():
        if label == R["B"]:
            continue
        a, b, d, scale, first, closing = verify(prefix, roster, paths)
        assert short(a, 2) == {
            (35, 52, 33, bytes([0, 1])): 1,
            (35, 52, 33, bytes([5, 1])): -1,
        }
        prices = T["WITH_MEMORY"]

        def price(term):
            if len(term) == 3:
                return 1
            x, y, z, word = term
            wait = prices.get((x, y, z), 1)
            if (x, y, z) == (35, 52, 33) and max(
                word.replace(bytes([6]), b"")[-2:]
            ) < 3:
                wait += 44
            return wait

        def cost(diff):
            return sum(n * price(k) for k, n in diff.items())

        assert cost(scale) == 47 and cost(first[52]) == 48 and cost(first[81]) == 4
        assert cost(closing[52]) == cost(closing[33]) == 33
        print(label, "Unit-flight example at 52 gives 44/47, receipt counts give zero.")
        assert cost(a) == cost(d) == 44 and cost(b) == 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
