"""Challenge the settled X catcher with one identical grant, then allow ordinary service."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OPEN = run_path(str(HERE / "opened_x.py"))
LAB, EXP, X, L, N = (OPEN[k] for k in ("LAB", "EXP", "X", "L", "N"))
REFERENCES = LAB["load"](HERE / "opened_x.json.gz")["flights"]


def shot(width, sense, case, destination):
    parked, ids = OPEN["flight"](width, sense, case, destination, assay=False)
    assert parked.settled
    reference = REFERENCES[f"{sense}/{case}/{destination}"]
    indices = (ids[X], ids[L])

    def counts():
        return [int(bank.debit.sum()), int(bank.credit.sum())]

    def clocks():
        return [int(a[i]) for i in indices for a in (bank.credit, bank.debit)]

    def prices():
        return {u: EXP["assay"](bank, ids, u) for u in (X, L)}

    bank = LAB["reserve"](parked, [ids[X]])
    before = prices()
    assert before == {u: reference["clear"][str(u)] for u in (X, L)}
    global_counts = [counts()]
    assert global_counts[0] == reference["counts"][-1]
    dates = [clocks()]
    old = LAB["book"](bank)
    LAB["admit"](bank, [ids[X]], limit=0)
    admitted = prices()
    global_counts.append(counts())
    dates.append(clocks())
    assert counts() == global_counts[0] and LAB["book"](bank) == old
    # The free service itself determines whether any station pays. A refusal
    # produces no fabricated receipt or elapsed tick for the waiting observers.
    while not bank.settled and int(bank.debit.sum()) == global_counts[0][0]:
        bank.advance(limit=1)
    global_counts.append(counts())
    dates.append(clocks())
    change = global_counts[-1][0] - global_counts[0][0]
    assert change == global_counts[-1][1] - global_counts[0][1] and change in (0, 1)
    if change:
        assert (
            bank.debit[ids[X]] == dates[0][1] + 1
            and bank.credit[ids[L]] == dates[0][2] + 1
        )
        ticket = [X, L, int(bank.words(ids[X])[-1]), int(bank.words(ids[L])[-1])]
    else:
        assert bank.settled
        ticket = None
    assert bool(change) == (destination == X and case != "blank")
    first = prices()
    bank.advance()
    assert bank.settled
    clear = prices()
    global_counts.append(counts())
    dates.append(clocks())
    final = LAB["book"](bank)
    assert all(final[u].startswith(w) for u, w in old.items())
    suffix = {
        u: w[len(old.get(u, "")) :] for u, w in final.items() if w != old.get(u, "")
    }
    return dict(
        before=before,
        admitted=admitted,
        first=first,
        clear=clear,
        ticket=ticket,
        suffix=suffix,
        counts=global_counts,
        clocks=dates,
    )


def take(width):
    return {
        "rows": {
            f"{sense}/{case}/{v}": shot(width, sense, case, v)
            for sense in (-1, 1)
            for case in ("flight", "last", "blank")
            for v in (X, N)
        }
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = take(3)
    assert result == take(4)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "catch_release.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both collars agree on all 12 one-grant release and silence trials, including all further payments to clearance."
    )
