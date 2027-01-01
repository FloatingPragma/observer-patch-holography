"""Exact interval of relative rates on the four later controls. See RATES.md."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PACE = run_path(str(HERE / "read.py"))
LOOP = run_path(str(HERE.parent / "loop/read.py"))


def audit(lab, key, table, preceding_mark):
    _, records = PACE["score"](lab, key, table, 98)
    sites, chart, books, sent, receipts, sample = records
    p, _, d, _, _, f, y = sites
    _, incoming, order = PACE["LINKS"]["project"](books, sent, ())
    # Add the preceding marker after checking it against H's own calibration.
    mark = lab["runs"][key]["marks"][0][21]
    assert mark == preceding_mark and set(sample) == set(range(23, 122))
    dates = {22: 28, **{j: k for j, (_, k) in sample.items()}}
    ys = {k: (y, receipts[y][j - 1]) for j, k in dates.items()}
    assert len(ys) == 100 and min(ys) == 28 and max(ys) == 156
    sends = []
    for u in (p, d):
        issues = [(u, i) for i, op in enumerate(books[u], 1)
                  if op == chart[u][0].index(f)]
        stream = {k: issues[k - 1] for k in range(28, 159)}
        sends.append(stream)
        for k in (28, 156):
            # U_k → F → Y. Then Y → F → U before U_(k+2).
            arrival = sent[stream[k]]
            release = incoming[ys[k]]
            assert arrival[0] == release[0] == f and arrival[1] < release[1]
            back = sent[y, ys[k][1] + 1]
            assert back[0] == f
            reply = next(sent[f, i] for i in range(back[1] + 1, len(books[f]) + 1)
                         if sent.get((f, i), (None,))[0] == u)
            assert reply[1] < stream[k + 2][1]

    # Integer representatives of the three weak boundary cases and a strict one.
    for period, floor, step, origin, strict in (
        (64, 0, 65, -28, 0),
        (64, 0, 63, 156, 0),
        (2, 1, 2, 2, 0),
        (4, 1, 4, 3, 1),
    ):
        def line(slot, step=step, origin=origin):
            return step * slot + origin

        args = order, incoming, sends, ys, line, 0, floor
        assert LOOP["extension"](*args, strict, period=period)
        if not strict:
            assert not LOOP["extension"](*args, 1, period=period)
    return len(sent)


def check():
    total = 0
    for ref, lab in zip(PACE["archive"]("books"), PACE["archive"]("late"), strict=True):
        assert ref["sites"] == lab["sites"]
        h = lab["sites"][1]
        book = bytes.fromhex(ref["runs"]["FS112"]["words"][str(h)])
        table = PACE["scale"](book)
        mark = sum(map(len, book.split(PACE["MIX"]["TRIPLE"])[:27]))
        assert mark not in table
        for key in lab["runs"]:
            total += audit(lab, key, table, mark)
    assert total == 64534
    return total, Fraction(63, 64), Fraction(65, 64)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
