"""Blind the receiving station on the second series, including its current door."""

from collections import Counter
from pathlib import Path
from runpy import run_path


V = run_path(str(Path(__file__).with_name("verify.py")))
B = V["B"]


def measure(d, reader, trial, stats):
    buyers = tuple(trial["buyers"])
    words = V["tape"](trial)
    spent, heard, incoming = B["matching"](d, words, buyers, reader.initial)
    observations = []
    for u, row in enumerate(incoming):
        earlier = 0
        for credit, (j, payer, _) in enumerate(row, 1):
            cuts = B["past"](incoming, u, j+1)
            latest, active, due = B["frontier"](d, words, cuts, buyers, reader.initial)
            assert due[u] == 0 and u in active
            latest[u] = None
            answer, fits, rejected = reader.incoming(latest, buyers, u)
            total = sum(answer.values())
            assert total == credit
            assert Counter(answer) == Counter(v for _, v, _ in row[:credit])
            if earlier:
                assert total-earlier == 1
                stats["intervals"] += 1
            earlier = total
            stats["receipts"] += 1
            stats["negative"] += rejected
            stats["ties"] += int(fits > 1)
            observations.append((payer, latest))
    return spent, heard, observations


def score(level):
    a, b = V["load"](level, True)
    ra = V["prepare"](a, level, False, True)
    rb = V["prepare"](b, level, True, True)
    assert ra.initial == rb.initial and ra.chart == rb.chart
    n = ra.n
    grants = [(i, j) for i in range(0, n, 5) for j in (i, (i+1) % n)]
    grants.append((0, 13) if not level else (7, 24))
    stats = Counter()
    for pair, one, two in zip(grants, a["trials"], b["trials"], strict=True):
        assert one["buyers"] == two["buyers"] == list(pair)
        spent, heard, x = measure(a, ra, one, stats)
        paid, received, y = measure(b, rb, two, stats)
        assert (spent, heard) == (paid, received)
        for (p, s), (q, t) in zip(x, y, strict=True):
            stats["changed payer"] += int(p != q)
            stats["changed panel"] += int(s != t)
    return dict(stats)


def check():
    for level in (0, 1):
        print(level, score(level), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
