"""Open the registered messages and compare complete native settlements."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "branch_settle.py"))


def encodings(base):
    for q in range(9):
        a, b = divmod(q, 3)
        for second in (False, True) if q else (False,):
            hands = base.hand.copy()
            hands[[273, 516, 520, 524, 514]] = 0
            if second:
                hands[514] = b
                k = (a+(b > 0)) % 3
                for u in (520, 524)[:k]:
                    hands[u] = 1
            else:
                hands[273], hands[516] = a, b
            yield q, int(second), hands


def capture():
    readers = sorted({*B["LEFT"], *B["RIGHT"], 514, 516, 527})
    for reverse in (False, True):
        base = B["prepare"](reverse, False)
        for q, code, hands in encodings(base):
            row = B["settle"](replace(base, hand=hands), readers)
            print(reverse, q, code, row["digest"], flush=True)
            yield dict(reverse=reverse, message=q, second=bool(code), **row)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    B["A"]["save"](HERE / "memory.json.gz", list(capture()), bool(sys.argv[1:]))
