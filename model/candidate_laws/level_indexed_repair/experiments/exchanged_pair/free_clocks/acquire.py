"""Acquire two unsteered releases and receiver notebooks on the complete sphere."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "check.py"))
PAIRS = ((63, 65), (2, 70), (63, 70), (2, 65), (0, 32))
TRIALS = PAIRS + tuple((u,) for u in sorted({v for pair in PAIRS for v in pair}))


def capture():
    bank = LAB["Settlement"](
        LAB["prepare"](level=1, placement=1, seed=1901, stock=4)
    ).advance()
    stations = LAB["np"].flatnonzero(bank.a.active).tolist()
    assert all(bank.stock[u] == 1 for u in stations)
    survey = {}
    for u in stations:
        survey[u] = dict(
            credit=int(bank.credit[u]),
            debit=int(bank.debit[u]),
            near=bank.near[u].tolist(),
            priority=bank.priority[u].tolist(),
            sent=bank.sent[u].tolist(),
            hand=int(bank.hand[u]),
        )
    trials = {}
    for pair in TRIALS:

        def run(reverse):
            child = LAB["reserve"](bank, pair)
            LAB["advance_reserved"](child, pair, reverse=reverse)
            assert (
                child.settled
                and not child.remaining
                and all(child.stock[u] == 1 for u in stations)
            )
            funds = [
                [u, pos, list(amounts)]
                for (u, pos), amounts in sorted(child.funding_log.items())
            ]
            assert funds == [
                [u, survey[u]["credit"] + survey[u]["debit"], [1]] for u in sorted(pair)
            ]
            books = {}
            for u in stations:
                tape = child.words(u)[
                    survey[u]["credit"] + survey[u]["debit"] :
                ].tobytes()
                if tape:
                    books[u] = tape.hex()
            return dict(funds=funds, books=books)

        case = run(False)
        assert case == run(True)
        trials["/".join(map(str, pair))] = case
    return dict(
        survey=survey, sink=bank.a.sink, opening=bank.fingerprint(), trials=trials
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the first acquisition.")
    path = HERE / "books.json.gz"
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        len(TRIALS), "ordinary pair and single releases reproduced in both enumerations"
    )
