"""Match each signed receipt and keep its measured predecessors."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "intake_clock/clock.py"))
R, L, read = C["R"], C["LAB"], C["MEM"]["read"]
DIGEST = "d8cd44d287ccaa7e13bb3d5a08ba01023efd06c6a1c94be22f7fc713fda263ee"


def records():
    old = dict(read(L["FILE"], C["DIGEST"]))
    for (mask, desc), panel in read(HERE / "trains.json.gz", DIGEST):
        books, marks = R["decode"](panel)
        if desc:
            earlier, stamps = R["decode"](old[mask])
            assert all(books[x][:len(row)] == row for x, row in earlier.items())
            assert [m[:72] for m in marks] == stamps
        ranks, sent = L["LEDGER"](books)
        C["reports"](books, sent, [(C["Z"], C["Y"], marks)])
        yield (mask, desc), books, ranks, sent


def order(books, ranks, sent):
    """Every payment from a reader follows exactly its first r receipts."""
    who = sorted(books)
    index = {x: i for i, x in enumerate(who)}
    parent = {(index[y], ranks[y, j][0]): (index[x], ranks[x, i][0])
              for (x, i), (y, j) in sent.items()}
    facts = {}
    zero = bytes(len(who))

    def through(x, i):
        if i == 0:
            return zero
        if (x, i) not in facts:
            a = through(x, i-1)
            u, j = parent.get((x, i), (x, 0))
            b = through(u, j)
            row = bytearray(map(max, a, b))
            assert row[x] == i-1
            row[x] = i
            facts[x, i] = bytes(row)
        return facts[x, i]

    for i, x in enumerate(who):
        n = sum(c >= 3 for c in books[x])
        assert n >= 84
        through(i, n)
    return who, facts
