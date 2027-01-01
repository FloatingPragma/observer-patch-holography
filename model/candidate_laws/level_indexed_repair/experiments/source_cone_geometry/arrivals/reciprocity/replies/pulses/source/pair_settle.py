"""Run the 21 sealed source alternatives and a matched detector control."""

from dataclasses import replace
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "settle.py"))
A, G, FEEDERS, CELLS = (S[k] for k in ("A", "G", "FEEDERS", "CELLS"))
TURNS = 366


def funding(a):
    S["prepare"](a)  # Check the contact sets on this complete sphere.
    stock = a.active.astype(A["np"].int32)
    inputs = {v: sum(w in FEEDERS for w in a.near[v]) for v in CELLS}
    for h in FEEDERS:
        support = sum(TURNS-1 if v in FEEDERS else (TURNS-2)*inputs.get(v, 0)//3
                      for v in a.near[h])
        stock[h] += 3*TURNS-support
    assert a.stock.sum()-stock.sum() == 145
    return stock


def capture():
    path = G["PATHS"][-1]
    starts = [s for n in range(3) for s in combinations_with_replacement(path, n)]
    for seed in (50311, 51647):
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
            base = funding(a)
            roster = {h: [a.near[h].tolist(), a.priority[h].tolist()]
                      for h in FEEDERS | CELLS}
            assert tuple(a.near[541]) == (516, 542, 530) and a.near[542, 1] == 541
            for control in (False, True):
                hand = a.hand.copy()
                hand[542], hand[541] = 1, (0 if control else 1)
                trials = []
                for extra in starts:
                    stock = base.copy()
                    for h in extra:
                        stock[h] += 1
                    stock[0] += 145-len(extra)
                    assert stock.sum() == 10200
                    start = replace(a, stock=stock, hand=hand)
                    bank = A["Settlement"](start).advance()
                    other = A["Settlement"](start).advance(reverse=True)
                    assert bank.settled and other.settled
                    assert bank.fingerprint() == other.fingerprint()
                    words = {h: bytes(bank.words(h)[:2220]).hex() for h in roster}
                    trials.append(dict(digest=bank.fingerprint(), words=words, extra=extra))
                print(seed, flip, control, len(trials), flush=True)
                yield dict(seed=seed, reverse=flip, control=control, roster=roster, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "pair.json.gz", list(capture()), bool(sys.argv[1:]))
