"""Retain the receipt order but date only receipts followed by an issue."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "extension.py"))
D, A = E["D"], E["A"]
I = run_path(str(HERE.parent / "inlet_clock/check.py"))


def closes(word):
    """Require a recorded next issue, even at the archive boundary."""
    n = 0
    for i, op in enumerate(word):
        if op >= 3:
            n += 1
            if i+1 < len(word) and word[i+1] < 3:
                yield n


def selected(books, who, paths, cap):
    # Keep the original receipt indices. For a dated end j only the
    # last dated predecessor at each other reader can bind.
    previous = []
    for x in who:
        ends = set(closes(books[x]))
        row = [0]
        for k in range(1, cap+1):
            row.append(k if k in ends else row[-1])
        previous.append(row)

    for v, row in enumerate(previous):
        for j in range(1, cap+1):
            if row[j] == j:
                yield v, j, [previous[u][min(i, cap)]
                             for u, i in enumerate(paths[v, j])]


def strict(edges, size):
    # Costs are integers. An extra 1/(size+1) per edge rejects zero
    # cycles but preserves the sign of every negative simple cycle.
    return D["offsets"]({pair: (size+1)*w + 1 for pair, w in edges.items()})


def rates():
    out = {}
    for (mask, desc), trials in A["read"](HERE / "extension.json.gz", E["DIGEST"]):
        assert not desc and trials[0] == trials[1]
        books, marks = A["R"]["decode"](trials[0])
        ranks, sent = A["L"]["LEDGER"](books)
        A["C"]["reports"](books, sent, [(E["Y"], E["X"], marks)])
        who, paths = A["order"](books, ranks, sent)
        assert len(who) == 85
        prices = {x: 75 if x in (E["H"], E["X"]) else 74 for x in who}
        g = [prices[x] for x in who]
        ends = list(selected(books, who, paths, 159))

        def edges(error):
            den, num = error.denominator, error.numerator
            bounds = {}
            for v, j, pred in ends:
                for u, i in enumerate(pred):
                    if u != v and i:
                        w = (den*i-num)*g[u] - (den*j+num)*g[v]
                        if (u, v) not in bounds or w > bounds[u, v]:
                            bounds[u, v] = w
            return bounds

        limit = edges(F(70, 149))
        assert D["offsets"](limit) and not strict(limit, len(who))
        assert strict(edges(F(145, 298)), len(who))
        assert not D["offsets"](D["bounds"](who, paths, 159, prices, F(145, 298)))
        assert strict(D["bounds"](who, paths, 159, prices, F(5, 7)), len(who))
        repeated = sum(marks[0][j]-marks[0][j-12] == 12 for j in range(88, 96))
        out[mask] = len(ends), repeated
    assert set(out) == {19, 25} and sum(n for _, n in out.values()) == 15
    return out


def payers():
    totals = Counter()
    passed = 0
    for books, pairs in I["panels"]():
        rank, sent = I["L"]["LEDGER"](books)
        I["G"]["reports"](books, sent, pairs)
        incoming = {v: k for k, v in sent.items()}
        for x in I["SITES"]:
            history = I["trace"](x, books, incoming, rank, totals)
            rows = [history[k-1] for k in closes(books[x])]
            for y in history[-1][0]:
                for z in history[-1][0]:
                    if y != z:
                        passed += I["width"]([3*q[y]-c[z] for q, c in rows
                                              if y in c and z in c]) <= 2
    assert (passed, totals["swaps"]) == (280, 1260)
    return passed, totals["swaps"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(rates(), payers())
