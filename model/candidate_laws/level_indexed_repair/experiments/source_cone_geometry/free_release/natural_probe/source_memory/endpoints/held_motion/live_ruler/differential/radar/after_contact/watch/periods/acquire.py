"""Start the local pulse buyer at named, already signed cuts of the free flight."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parents[1] / "acquire.py"))
CLOCK, LIVE, N, READER = (A[k] for k in ("CLOCK", "LIVE", "N", "READER"))
GATES = {
    2: (258, 281, 9, 2),
    4: (258, 281, 9, 4),
    8: (258, 281, 9, 6),
    103: (123, 106, 12, 12),
    867: (381, 356, 12, 12),
    877: (213, 214, 12, 12),
}


def expose(cut, r, k, dose, span, chart, science):
    bank = N["reserve"](cut, {k: dose + 1})
    if not science:
        assert bank.stock[r] == 2
        bank.stock[r] -= 1
        bank.stock[bank.a.sink] += 1
    bank.mask[:] &= 24
    if science:
        bank.mask[r] |= 1
    if dose:
        bank.mask[k] |= 2
    N["advance_reserved"](bank, {k: dose}, limit=0)
    for _ in range(span + 8):
        if bank.settled:
            break
        bank.advance(limit=1)
    return LIVE["pages"](cut, bank, chart)


def run():
    chart, _, blank, specimens = CLOCK["specimens"](2)
    archived = LIVE["load"](HERE.parents[1] / "books.json.gz")["cases"]
    arms = {}
    for prep, source in (("direct", specimens["direct"][2]), ("caught", blank)):
        base = LIVE["purchase"](source, {268: 1})
        path, _ = READER["flight"](
            archived[prep]["flights"]["258"], 258, chart, base.a.sink
        )
        pilot = N["reserve"](base, {258: 1})
        N["advance_reserved"](pilot, {258: 1}, limit=0)
        cases = {}
        for i, (h, _, v) in enumerate(path, 1):
            before = int(pilot.debit[h])
            while pilot.debit[h] == before:
                pilot.advance(limit=1)
            if i not in GATES:
                continue
            r, k, dose, span = GATES[i]
            if v != r:
                continue
            words = LIVE["pages"](base, pilot, chart)
            check, end = READER["flight"](words, 258, chart, base.a.sink)
            assert check == path[:i] and end == r
            branch = {}
            conditions = [
                ("combined", dose, True),
                ("bare", 0, True),
                ("pilot", dose, False),
            ]
            for key, n, science in conditions:
                branch[key] = expose(pilot, r, k, n, span, chart, science)
            cases[i] = dict(
                branch=branch,
                start={u: [int(pilot.debit[u]), int(pilot.credit[u])] for u in (r, k)},
            )
            print(prep, i, flush=True)
            if i == max(GATES):
                break
        arms[prep] = cases
    return arms


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions")
    CLOCK["LAB"]["archive"](HERE / "books.json.gz", run(), bool(sys.argv[1:]))
