"""Exercise a capped recurrence search with a work counter at the shared door."""

from array import array
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire_pair import (  # noqa: E402
    DONORS,
    PAIRS,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    prepare_first,
    report,
    reserve,
    segment,
    since,
    source_archive,
)

# Number of registered tasks that represents one unit at a cap of three.
UNIT = 6
PATHS = [(0, 0), (1, 1), (0, 1, 0), (0, 1, 2, 0), (0, 1, 2, 4), (1, 0, 3, 1)]


def acquire_path(cold, historic, placements):
    source = prepare_first(cold, historic, placements[0])
    first = None
    trials = []
    for j, mask in enumerate(placements[1:], start=1):
        last = {h: int(source.debit[h] + source.credit[h]) for h in DONORS}
        if first is None:
            first = last
        separator, bridge = segment(source, {h: 2 for h in DONORS})
        second, words = segment(separator, grants(mask, PAIRS, "location"))
        bank, compared, agree = report(second, "truth", first, last)
        # One port load at home 30 sees exactly one output per complete turn
        # of 15. The denominating six is fixed before choosing any source.
        work = reserve(bank, {15: 3 * UNIT})
        start = checkpoint(work)
        advance_reserved(work, {15: 3 * UNIT}, limit=0)
        if not agree:
            pay(work, array("i", [15]) * (3 * (UNIT // j)))
        trial = dict(
            separator=bridge, source=words, comparison=compared, work=since(work, start)
        )
        trials.append(trial)
        if agree or j == 3:
            break
        close = checkpoint(work)
        work.advance()
        assert work.settled and (work.stock[work.a.active] == 1).all()
        # The full intervening receipts let the reader date the next trial.
        trial["clear"] = since(work, close)
        source = work
    return trials


def runs():
    historic = source_archive(1501)
    cold = Settlement(prepare(202, seed=1501, stock=4, reverse_priority=True)).advance()
    return {
        "/".join(map(str, path)): acquire_path(cold, historic, path) for path in PATHS
    }
