"""Separate a lasting displacement from a change of frequency at 516 and 530."""

from collections import Counter
from itertools import accumulate, islice
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "pair.py"))
R = T["R"]


def exposure(book, receiver, reference):
    """Use only the receiver's first 360 bounded intakes. No source commissioning."""
    word = []
    for got, paid in islice(R["blocks"]({receiver: book}, receiver, True), 361):
        assert len(paid) == 3 and 541 in paid
        if not got:
            assert not word
            continue
        assert got[reference] == (reference, receiver, len(word)+1)
        word.append(int(541 in got))
    assert len(word) == 360
    return word


def check():
    scores = Counter()
    for row in T["load"]():
        blank = {}
        for trial in row["trials"]:
            books, _ = R["tickets"]({"contacts": row["roster"]}, trial)
            for u, v in ((516, 519), (530, 397)):
                word = exposure(books[u], u, v)
                first, second = word[72:216], word[216:]
                assert first.count(0) == 1
                assert second == first
                scores["predictions"] += len(second)
                # Compare preparations only after the within-book prediction.
                extra = tuple(trial["extra"])
                if not extra:
                    blank[u] = word
                    continue
                shift = (first.index(0)-blank[u][72:216].index(0)) % 144
                assert shift == T["MENU"][extra]
                lead = list(accumulate(a-b for a, b in zip(word, blank[u])))
                assert set(lead) == {0, 1}
                scores["shifted"] += 1
                scores["prefixes"] += len(lead)
    return dict(scores)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
