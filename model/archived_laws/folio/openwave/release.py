"""Follow one moving surplus by joining delivered payments at each holder."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

from .. import candidate as law, readings
from model.executable_model.carrier import federation

FILE = Path(__file__).with_suffix(".json")
SEED, N = 202612220000, 256
SOURCE, TARGET, COMPENSATOR = 6, 10, 2
CHECKPOINTS = (3, 4, 12, 32, 64, 128, 256, 512)


def opening(board, like):
    q = [0] * (law.M * board.cells)
    q[SOURCE] = 1
    q[TARGET] = 1 if like else -1
    q[COMPENSATOR] = -2 if like else 0
    return q


def theory(board):
    # Counts of paths with no encounter at the deficit in their first n payments.
    neighbours = law.contacts(board)
    assert law.M == 12 and law.MARKS == (2, 10)
    for i, row in enumerate(neighbours):
        assert all(i in neighbours[j] for j in row)
        assert Counter((j - i) % 12 for j in row) == {0: 6, 1: 3, 11: 3}
    counts = [int(i == SOURCE) for i in range(len(neighbours))]
    survival = {}
    for n in range(1, max(CHECKPOINTS) + 1):
        counts = [
            sum(counts[j] for j in row) if i != TARGET else 0
            for i, row in enumerate(neighbours)
        ]
        if n in CHECKPOINTS:
            survival[str(n)] = round(float(Fraction(sum(counts), 12**n)), 10)
    # Interior tabs, killed at 2 and 10. Check the exit and hitting-time equations.
    h = [Fraction(i, 8) for i in range(9)]
    t = [2 * i * (8 - i) for i in range(9)]
    for i in range(1, 8):
        assert 4 * h[i] == h[i - 1] + 2 * h[i] + h[i + 1]
        assert 4 * t[i] == 4 + t[i - 1] + 2 * t[i] + t[i + 1]
    conditional = [
        p * h[4 + step] / h[4]
        for step, p in zip((-1, 0, 1), [Fraction(1, 4), Fraction(1, 2), Fraction(1, 4)])
    ]
    assert conditional == [Fraction(i, 16) for i in (3, 8, 5)]
    return dict(
        survival=survival,
        p10=float(h[4]),
        mean_exit=t[4],
        first_given_10=list(map(float, conditional)),
    )


def path_and_clocks(board, pages, like):
    # Independent retrieval by matching transfer copies. Ignore any order between
    # unrelated holders. The one ordinary surplus fixes the prefix uniquely.
    assert law.deliver(board, pages, 0) == law.deliver(board, pages, 19) == pages
    visits, _, _ = readings.visits_from_pages(board, pages)
    start = [x[0] for p in pages for x in p["accounts"]]
    assert start == opening(board, like)
    ranks = Counter()
    cursors = Counter()
    prefix = []
    at = SOURCE
    while True:
        home, tab = divmod(at, 12)
        k = ranks[at]
        assert k < len(visits[at])
        dest, first, y, w = visits[at][k]
        pos = cursors[at]
        words = pages[home]["names"][tab][pos : pos + w]
        assert words[-1][4] == dest and words[0][0] == first
        assert len(words) == w and sum((r[0] & 3) == 3 for r in words) == y
        assert (dest - at) % 12 in (0, 1, 11)
        ranks[at] += 1
        cursors[at] += w
        prefix.append((at, dest, k, first, y, w, words))
        at = dest
        if at % 12 in law.MARKS:
            break
    result = list(prefix)
    if not like:
        while at != TARGET:
            k = ranks[at]
            dest, first, y, w = visits[at][k]
            ranks[at] += 1
            result.append((at, dest, k, first, y, w, []))
            at = dest
        assert sum(map(len, visits)) == len(result)
        assert not visits[TARGET]
        hits = [e for p in pages for e in p["received"] if e[4] == TARGET]
        assert len(hits) == 1 and hits[0][-1] == -1
    return prefix, result


def totals(prefix):
    X = Y = W = 0
    time = [0.0] * 3
    for _, _, k, first, y, w, _ in prefix:
        u = 1 + k / law.B
        x = first & 1
        X += x
        Y += y
        W += w
        time[0] += u * x
        time[1] += y / u**2
        time[2] += w / u**4
    return [X, Y, W], [round(x, 9) for x in time]


def one(board, seed):
    pages = law.settle(board, opening(board, False), seed=seed)
    trial = law.settle(board, opening(board, True), seed=seed)
    a, path = path_and_clocks(board, pages, False)
    b, _ = path_and_clocks(board, trial, True)
    assert a == b
    stop = a[-1][1]
    if stop == TARGET:
        # The destination was marked and had no earlier payment or receipt.
        for pair, prior in ((pages, -1), (trial, 1)):
            e = next(e for e in pair[0]["received"] if e[4:6] == [TARGET, 1])
            assert e[-1] == prior and e[2] == 1
        assert any(e[0] == TARGET and e[2] == 2 for e in trial[0]["sent"])
    clocks, cal = totals(a)
    return dict(
        seed=seed,
        opposite=readings.digest(pages),
        like=readings.digest(trial),
        first=a[0][1] % 12 - 6,
        exit=stop,
        steps=len(a),
        lifetime=len(path),
        clocks=clocks,
        calibrated=cal,
        fresh=sum(k == 0 for _, _, k, *_ in path),
        delays=sum(k == 1 and first != 15 for _, _, k, first, *_ in path),
        returned=sum(k == 1 for _, _, k, *_ in path),
        refusals=sum(w - 1 for *_, w, _ in path),
        path=[SOURCE] + [j for _, j, *_ in path] if seed == SEED else None,
    )


def run():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    board = federation(0)
    empty = law.settle(board, [0] * 240, seed=SEED)
    assert not any(page["sent"] or page["received"] for page in empty)
    predicted = theory(board)
    rows = [one(board, SEED + i) for i in range(N)]
    upper = [r for r in rows if r["exit"] % 12 == 10]
    survival = {str(n): sum(r["lifetime"] > n for r in rows) for n in CHECKPOINTS}

    def counts(group):
        return [sum(r["first"] == d for r in group) for d in (-1, 0, 1)]

    def stats(key):
        v = np.array([r[key] for r in rows], dtype=float)
        return dict(
            mean=np.round(v.mean(axis=0), 6).tolist(),
            se=np.round(v.std(axis=0, ddof=1) / sqrt(N), 6).tolist(),
        )

    summary = dict(
        pairs=N,
        steps=stats("steps"),
        clocks=stats("clocks"),
        calibrated=stats("calibrated"),
        first=counts(rows),
        upper_first=counts(upper),
        upper=len(upper),
        contacts=[r["seed"] for r in rows if r["exit"] == TARGET],
        survival=survival,
        **{
            k: sum(r[k] for r in rows)
            for k in ("fresh", "returned", "delays", "refusals", "lifetime")
        },
    )
    return dict(theory=predicted, summary=summary, rows=rows)


if __name__ == "__main__":
    report = run()
    body = json.dumps(report, indent=1, sort_keys=True) + "\n"
    if sys.argv[1:] == ["--record"]:
        with FILE.open("x") as out:
            out.write(body)
    assert FILE.read_text() == body
    print(json.dumps({k: report[k] for k in ("theory", "summary")}, indent=2))
    print(sha256(body.encode()).hexdigest())
