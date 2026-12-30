"""Project all 252 source-96 books onto a sum of directional transmission times."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
HELD = run_path(str(HERE / "read.py"))
MODEL = HELD["MODEL"]
PROP = MODEL["PROP"]
WEIGHTS = (1, 1, Fraction(9, 2), Fraction(5, 2), 1, 1, 1, 1, 1, 1, 1, 6)


def projected(label, book, pay, receive, weights=WEIGHTS):
    out = {}
    for (x, y, *coeff), evidence in MODEL["constraints"](book, pay, receive).items():
        offset = sum(a * b for a, b in zip(weights, coeff))
        PROP["save"](out, (x, y), offset, frozenset((label, *pair) for pair in evidence))
    return out


def all_trials():
    check = HELD["CHECK"]
    stock, _, roster, sink, _ = check["PREP"]["PREP"]["survey"]()
    stock.update(run_path(str(HERE / "survey.py"))["extension"]())
    paths = [HERE.parents[1] / "books.json.gz", HERE.parent / "books.json.gz",
             HERE / "books-3.json.gz", HERE / "books-4.json.gz"]
    for dose, path in enumerate(paths, 1):
        for name, rec in HELD["BASE"]["records"](path).items():
            pay, receive = check["tickets"](rec, stock, roster, sink)
            yield (dose, name), rec["books"], pay, receive


def elapsed_ratios(trials):
    """Exact projection over *all* positive opcode weights; no floating point fit."""
    baseline = (1, 1, *WEIGHTS)
    # The first two directions grow one gap at 35 while preserving both lags.
    # The third grows both lags equally and their sum by exactly the last gap.
    first_gap = (0, 0,  0, 1, 0, 0, 0, 0,  0, 0, 0, 0, 0, 1)
    last_gap =  (0, 0,  0, 0, 1, 0, 0, 0,  0, 0, 0, 0, 0, 1)
    sharp =     (1, 1,  0, 0, 1, 1, 0, 0,  0, 1, 0, 0, 0, 1)
    # Exact inequalities from the two 18/1 experiments. Their sum is
    # 2(last gap - round trip) > weight18[2] + weight18[4].
    one = (-1,-1, -1,-1,0,0,-1,-1, 0,1,0,0,0,1)
    two = (-1,-1,  1,1,2,2,1,1, 0,-1,-1,0,-1,-1)
    all_rows = set()
    found = set()
    for label, books, pay, receive in trials:
        rows = MODEL["constraints"](books, pay, receive)
        all_rows.update(rows)
        for case, needed in (((1, "18/1"), one), ((2, "18/1"), two)):
            if label == case:
                assert needed in rows
                found.add(case)
        if label == (1, "35/2"):
            word = bytes.fromhex(books["35"])
            credits = [i for i, op in enumerate(word) if op >= 3]
            assert [list(word[i+1:j+1]) for i, j in zip(credits, credits[1:])][-2:] == [
                [1, 5], [2, 3]]
    assert found == {(1, "18/1"), (2, "18/1")} and len(all_rows) == 13507
    assert tuple(a+b for a,b in zip(one,two)) == (-2,-2, 0,0,2,2,0,0, 0,0,-1,0,-1,0)
    for weight, strict in ((baseline, True), (first_gap, False),
                           (last_gap, False), (sharp, False)):
        lower = min(sum(a*b for a,b in zip(row,weight,strict=True)) for row in all_rows)
        assert lower > 0 if strict else lower >= 0
    for direction, change in ((first_gap, (1,0,0)), (last_gap, (0,1,0)), (sharp, (0,2,2))):
        assert (direction[3]+direction[7], direction[4]+direction[5],
                direction[0]+direction[1]) == change
    # Positive multiples added to baseline preserve every strict comparison.
    # On the sharp family, divide by 1+t to keep both lags fixed at one.
    # Convexity and continuity fill the interiors between the limits.
    print("With both lags fixed, the final / preceding gap at 35 fills (0,infinity).")
    print("Round trip / that final gap fills (0,1) over the same 252 preparations.")


def main():
    trials = list(all_trials())
    rows = [projected(*trial) for trial in trials]
    assert len(rows) == 252
    assert all(a+b+k > 0 for r in rows for (a,b), (k, _) in r.items())
    lo, hi, bad, *_ = PROP["round_trip"](rows)
    assert not bad
    print("At source budget 96 the second calendar fits 252/252 at x=y=1.",
          "The open interval for their common sum is", lo, hi)
    elapsed_ratios(trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
