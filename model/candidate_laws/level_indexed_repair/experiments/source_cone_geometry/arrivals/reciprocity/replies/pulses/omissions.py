"""Forecast two individual missing payments from 527's timed word."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

PHASE = run_path(str(Path(__file__).with_name("phase.py")))
R, P = PHASE["R"], PHASE["P"]
READERS = (516, 530)


def forecast(links, table):
    """No detector books. The last station supplies only its incoming comparisons."""
    # Only the three incoming streams at 541. The two supplies pay on
    # every intake, bracketing the end or beginning of its priority list.
    incoming = links[541]
    assert all(t[1] == 541 for t in incoming)
    ordinary = incoming[0][0] == 516
    if not ordinary:
        incoming = incoming[::-1]
    through = {c: (a, b) for a, b, c in zip(incoming, incoming[1:], incoming[2:])
               if (a[0], b[0], c[0]) == (516, 530, 542)}
    via = {sent[537]: through[sent[541]] for _, sent in R["blocks"](links, 542)
           if 537 in sent and sent.get(541) in through}
    by = {sent[524]: via[got[542]] for got, sent in R["blocks"](links, 537)
          if 524 in sent and got.get(542) in via}
    start = {got[527]: by[got[537]] for got, _ in R["blocks"](links, 524)
             if 527 in got and got.get(537) in by}

    sample = []
    for got, sent in R["blocks"](links, 527, True):
        for h in got:
            if h != 522:
                sample.append(("L" if h == 520 else "R", sent[524]))
            if len(sample) == 258:
                break
        if len(sample) == 258:
            break
    _, end, _, times, period = table["".join(c for c, t in sample[20:])]
    for back, (_, ticket) in enumerate(reversed(sample[-30:])):
        if ticket in start:
            ref = times[(end-back-1) % len(times)]
            return back, start[ticket], ((40-ref) % period, (95-ref) % period)
    raise AssertionError("No reference in the calibration window")


def receipts(book, anchor, shared):
    """Use only the observer's own issues to 541 as boundaries."""
    assert anchor in shared and anchor[2]+144 <= 312
    i = book.index(anchor)
    values = []
    for k in range(144):
        end = (*anchor[:2], anchor[2]+k+1)
        assert end in shared
        j = book.index(end, i+1)
        heard = [t for t in book[i+1:j] if t[0] == 541]
        assert len(heard) <= 1 and all(t in shared for t in heard)
        values.append(len(heard))
        i = j
    return values


def check():
    total, refs = Counter(), Counter()
    for row in PHASE["archive"]():
        table = P["calibrate"](row["reverse"], True)
        for key, trial in row["trials"].items():
            if key.startswith("short/"):
                continue
            books, shared = R["tickets"](row, trial)
            route = {h: books[h] for h in (527, 524, 537, 542)}
            route[541] = [t for t in books[541] if t[1] == 541]
            back, anchors, predicted = forecast(route, table)
            refs[back] += 1
            assert (predicted[1]-predicted[0]) % 144 == 55
            for u, t, gap in zip(READERS, anchors, predicted):
                data = receipts(books[u], t, shared)
                assert [i for i, n in enumerate(data) if n == 0] == [gap]
                total["positions"] += len(data)
                total["gaps"] += data.count(0)
                total["shift_misses"] += sum(n != int(i != (gap+1) % 144)
                                             for i, n in enumerate(data))
    return dict(total), dict(refs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions and run without arguments.")
    print(check())
