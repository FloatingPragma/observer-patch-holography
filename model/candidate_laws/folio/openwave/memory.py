"""Interchange two excursions and follow the name on successive payments."""

from collections import Counter
from decimal import Decimal, ROUND_CEILING, localcontext
from itertools import pairwise
import json
from math import comb, isclose, log
from pathlib import Path
import sys

from . import release
from .. import candidate as law, readings


FILE = Path(__file__).with_suffix(".json")


def lower_tail_ceiling(n, hits):
    """Upper bound the LOWER binomial tail for retention 43/5000."""
    # p = (1 + 11 * 43/5000) / 12. Bound each nonnegative operation upwards.
    a, b = 5473, 60000 - 5473
    with localcontext() as ctx:
        ctx.prec = 40
        ctx.rounding = ROUND_CEILING
        term = (
            Decimal(comb(n, hits))
            * Decimal(a) ** hits
            * Decimal(b) ** (n - hits)
            / Decimal(60000**n)
        )
        total = term
        for k in range(hits, max(0, hits - 256), -1):
            term = term * k * b / ((n - k + 1) * a)
            total += term
        j = max(0, hits - 256)
        # All subsequent ratios are at most j*b/((n-j+1)*a).
        den = (n - j + 1) * a - j * b
        assert den > 0
        return total + term * j * b / den


def names_on_path(pages, path):
    tickets = [
        [w[1:3] for w in words if w[0] == 15]
        for page in pages
        for words in page["names"]
    ]
    return [tickets[i][k] for i, _, k, *_ in path]


def tally(table, names):
    for (left, _), (right, _) in pairwise(names):
        table[left][right] += 1


def summarize(table):
    return dict(
        pairs=sum(map(sum, table)),
        equal=sum(row[i] for i, row in enumerate(table)),
        best=sum(max(row) for row in table),
        table=table,
    )


def exchange(path):
    """First complete four-payment block of two distinct immediate returns."""
    for n in range(0, len(path) - 4, 4):
        x, a, y, b, z = [row[0] for row in path[n : n + 5]]
        if x == y == z and a != b:
            return n
    return None


def swapped(pages, path, n):
    # Change only the two successful destination choices at x. Participant
    # versions on the incoming receipts at a and b stay with those holders.
    from copy import deepcopy

    result = deepcopy(pages)
    x, _, k, *_ = path[n]
    h, t = divmod(x, law.M)
    paid = [e for e in result[h]["sent"] if e[0] == x and e[3] == 15]
    words = [w for w in result[h]["names"][t] if w[0] == 15]
    u, v = paid[k : k + 2]
    u[4:], v[4:] = v[4:], u[4:]
    words[k][4], words[k + 1][4] = u[4], v[4]
    # The return to x immediately follows each departure at x, even if
    # there are refused questions at the intermediate holder.
    for offset, outbound in [(3, u), (1, v)]:
        sender, recipient, rank, *_ = path[n + offset]
        assert sender == outbound[4] and recipient == x
        back = [
            e for e in result[sender // law.M]["sent"] if e[0] == sender and e[3] == 15
        ][rank]
        assert back[4] == x
        back[5] = outbound[1] + 1
    for p in result:
        p["received"] = []
    for p in result:
        for event in p["sent"]:
            if len(event) == 7:
                result[event[4] // law.M]["received"].append(event)
    return result


def cost(k, other):
    a, b = 1 + k / law.B, 1 + other / law.B
    return a * log(a / b) - a + b


def audit_exchange(board, pages, path, n):
    other = swapped(pages, path, n)
    _, alt = release.path_and_clocks(board, other, False)
    assert exchange(alt) == n
    assert path[n + 4 :] == alt[n + 4 :]
    assert [p["accounts"] for p in pages] == [p["accounts"] for p in other]
    assert pages == swapped(other, alt, n)

    def block(p):
        return [r[0] for r in p[n : n + 5]]

    x, a, _, b, _ = block(path)
    assert block(alt) == [x, b, x, a, x]

    def total(p):
        rank = Counter(row[0] for row in p[:n])
        value = 0.0
        for i, j, k, *_ in p[n : n + 4]:
            assert k == rank[i]
            value += cost(rank[i], rank[j])
            rank[i] += 1
        return value, rank

    v, end = total(path)
    w, end2 = total(alt)
    assert end == end2
    i, j, k = [r[2] for r in (path[n], path[n + 1], path[n + 3])]
    m = law.B
    delta = (log((m + j) / (m + k)) + (j - k) * log((m + i + 2) / (m + i + 1))) / m
    assert isclose(v - w, delta, abs_tol=2e-14)
    assert (delta == 0) == (j == k)
    return dict(
        start=n,
        route=block(path),
        ranks=[i, j, k],
        difference=round(delta, 12),
        next_holder=path[n + 4][1],
        changed=readings.digest(other),
    )


def measure():
    board = release.federation(0)
    rows = json.loads(release.FILE.read_text())["rows"]
    assert len(rows) == release.N
    counts = [[0] * law.M for _ in range(law.M)]
    examples = []
    for i, r in enumerate(rows):
        assert r["seed"] == release.SEED + i
        pages = law.settle(board, release.opening(board, False), seed=r["seed"])
        assert readings.digest(pages) == r["opposite"]
        _, path = release.path_and_clocks(board, pages, False)
        assert len(path) == r["lifetime"]
        tally(counts, names_on_path(pages, path))
        n = exchange(path)
        if n is not None:
            examples.append(
                dict(seed=r["seed"], **audit_exchange(board, pages, path, n))
            )
    data = summarize(counts)
    bound = lower_tail_ceiling(data["pairs"], data["best"])
    assert bound < Decimal(".01")
    return dict(
        replays=len(rows),
        names=data,
        probability_upper=str(bound),
        matched=len(examples),
        unequal=sum(e["difference"] != 0 for e in examples),
        examples=examples,
    )


if __name__ == "__main__":
    report = measure()
    if sys.argv[1:] == ["--write"]:
        with FILE.open("x") as f:
            f.write(json.dumps(report, indent=1) + "\n")
    assert json.loads(FILE.read_text()) == report
    print(
        {k: report[k] for k in ("replays", "matched", "unequal", "probability_upper")}
    )
    print(next(e for e in report["examples"] if e["difference"] != 0))
    print({k: v for k, v in report["names"].items() if k != "table"})
