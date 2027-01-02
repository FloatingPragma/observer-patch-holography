"""One more observer puts a deadline on the late questions. See FOURTH_WAIT.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "ingress.py"))
W = G["W"]


def advances(r):
    b = G["T"]["P"]["decode"](r.report()[0], r.rev)
    arcs = G["T"]["predecessors"](b)
    receipts = {u: [i for i, z in enumerate(w, 1) if z > 0] for u, w in b.items()}

    def mark(u, v, j):
        past = G["past"](arcs, (v, j))
        return max([0] + [i for i, t in enumerate(receipts[u], 1) if (u, t) in past])

    assert [receipts[23][j - 1] for j in (10, 17, 20)] == [19, 33, 38]
    for v, first, last, lo, hi, paid, back, prior in (
        (40, 4, 7, 10, 20, 39, 22 - int(r.rev), 4),
        (10, 8, 10, 17, 20, 40, 37 + int(r.rev), 9),
    ):
        for count, n in ((first, lo), (last, hi)):
            j = receipts[v][count - 1]
            assert mark(23, v, j) == n > mark(23, v, j - 1)
        assert (23, paid) in arcs[v, receipts[v][last - 1]]
        assert mark(v, 23, back) == prior > mark(v, 23, back - 1)
        assert first <= prior


def arithmetic():
    # Shortest length l in pi units for six stops if one gap is longer.
    high = Q(418, 100)
    pi = Q(22, 7)
    assert high < min(Q(40, 3) / pi, 2 + Q(16, 3) / pi + Q(1, 2), 2 + Q(9, 4))
    low = Q(2, 3)
    cap = (high - 2) / 3
    assert cap < Q(780, 1000) and 2 / cap - 1 > Q(15, 10)
    assert high / low - 4 < Q(24, 10)
    for p in (6, 7):
        base = Q((p - 1) ** 2, p)
        top = Q(8 - p, 3 * 9 * (p - 1) * 4)
        assert base + top < (high if p == 6 else 6)
        assert 2 * p / 3 < p - 1
        assert Q(8 - p, 3 * (p - 1) * 9) / pi**2 > (
            Q(149, 100000) if p == 6 else Q(6, 10000)
        )


def check():
    arithmetic()
    data = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    assert [k for k, *_ in data] == [[rev, 0, 0, 1, 113, 118] for rev in (False, True)]
    for key, o, *rows in data:
        native = {
            n: (w, raw)
            for (a, n, b, m), w, raw in rows
            if (a, b) == (21, 38) and n == m
        }
        for n in (40, 60, 80):
            r = W["Replay"](o, key[0], 21, n, 38, n)
            while len(r.words[23]) < 42:
                assert any(r.stock.values())
                r.step()
            assert all(r.full.values()) and r.peak == {21: 24, 38: 27}
            advances(r)
            assert r.finish().report() == native[n]
    print(
        "Ordinary and reversed, six native books. Both return bounds and action margins pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
