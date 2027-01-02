"""Infer the placement locally, then price subsequent entries without a label."""

from collections import Counter
from fractions import Fraction as Q
from itertools import accumulate, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "price.py"))
W, B = P["W"], P["B"]


def classify(word):
    # Zero denotes collection. A first receipt already identifies the pair.
    if word[0] > 0:
        assert word[0] in (3, 23)
        return (3 if word[0] == 3 else 21, 38), 1
    assert word[:3] == [0, -3, -23] and word[3] in (0, 3)
    return (3 if word[3] == 3 else 21, 10), 4


def date(words, raw, rev, expected):
    w = B["P"]["decode"](words, rev)
    pair, r = classify(w[10])
    assert pair == expected
    stride = Q(3476, P["BLOCKS"][pair])
    changes = [b - a for a, b in pairwise(raw[0])]
    assert set(changes) <= {0, 1, 2, 3}
    times = iter(accumulate((385 if x else 242 for x in changes), initial=0))
    edges, order = P["graph"](w)
    bound = {}
    for u, i in order:
        prior = max((bound[e] for e in edges[u, i]), default=-1000)
        if u == 10:
            t = min(i, r) + stride * max(0, i - r) - 95
        elif u == 19 and w[u][i - 1] > 0:
            t = next(times)
        else:
            bound[u, i] = prior
            continue
        assert prior < t
        bound[u, i] = t
    assert next(times, None) is None
    return {u: bound[u, len(w[u])] for u in w}


def finite(words, raw, rev, pair):
    w = B["P"]["decode"](words, rev)
    if pair[1] == 10:
        assert bytes.fromhex(words[list(W["D"]).index(10)])[:3] == bytes([1, 2, 0])
        assert Counter(b - a for a, b in pairwise(raw[0][1:11])) == {0: 6, 3: 3}
        cuts = P["cuts"](w)
        if pair[0] == 3:
            assert (cuts[1][2], cuts[10][1]) == (26 + rev, 105)
        else:
            assert (cuts[1][1], cuts[10][2]) == (10, 83)
        assert 105 - 26 - rev > 83 - 10

    # Check two comparisons against 40's own receipts.
    edges, order = P["graph"](w)
    receipts = [(40, i) for i, v in enumerate(w[40], 1) if v > 0]

    def before(a, b):
        reached = {a}
        for e in order:
            if any(p in reached for p in edges[e]):
                reached.add(e)
        return b in reached

    if pair == (21, 38):
        assert before((10, 24), receipts[8]) and before(receipts[9], (10, 27))
        assert raw[1][9] - raw[1][8] == 3
        assert 3 * Q(3476, 36) < 385
    if pair == (21, 10) and rev:
        assert before(receipts[0], (10, 7)) and before((10, 19), receipts[2])
        assert raw[1][:3] == [120] * 3
        assert 12 * Q(3476, 86) > 2 * 242


def check():
    records = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    assert [r[0][0] for r in records] == [False, True]
    for key, opening, *cases in records:
        rev = key[0]
        assert key == [rev, 0, 0, 1, 113, 118]
        for u, v in P["BLOCKS"]:
            for n in (20, 40, 60, 80):
                words, raw = next(c[1:] for c in cases if c[0] == [u, n, v, n])
                assert W["Replay"](opening, rev, u, n, v, n).finish().report() == (
                    words,
                    raw,
                )
                date(words, raw, rev, (u, v))
                if n == 40:
                    finite(words, raw, rev, (u, v))
            head, period, *_ = W["CASES"][u, v]
            old, prev = None, {}
            for k in range(3):
                n = 16 + 40 * k
                run = W["Replay"](opening, rev, u, n, v, n).run(head + k * period)
                times = date(*run.report(), rev, (u, v))
                assert all(run.full.values())
                if old is not None:
                    assert (run.hand, run.lane, run.stock) == (
                        old.hand,
                        old.lane,
                        old.stock,
                    )
                    for s in W["D"]:
                        assert run.known[s] == [x + 12 for x in old.known[s]]
                        if k == 2:
                            assert times[s] == prev[s] + 3476
                old, prev = run, times
    print("Common start and recurrence verified at 20, 40, 60, 80 per donor.")
    for n, (name, sha) in B["PANELS"].items():
        data = W["R"]["read"](HERE / (name + ".json.gz"), sha)
        checked = set()
        for key, *rows in data:
            for (u, x, v, y), _, (words, raw) in rows:
                if x == y == n:
                    date(words, raw, key[0], (u, v))
                    checked.add((u, v, key[0]))
        assert len(checked) == 8
        print(n, "per donor, all eight comparisons passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
