"""Capture the two local chains while keeping the enrollment key separate."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "design.py"))
A = run_path(str(HERE.parents[1] / "acquire.py"))
FEEDERS = set().union(*G["ROUTES"])
CELLS = set().union(*G["PATHS"])


def prepare(a):
    assert A["VERSION"] == "level_indexed_repair/0.1"
    assert len(FEEDERS) == 24 and not FEEDERS & CELLS
    for route in G["ROUTES"]:
        assert all(v in a.near[u] for u, v in zip(route, route[1:]))
    for path in G["PATHS"]:
        for i, u in enumerate(path):
            near = set(a.near[u])
            assert (a.sink in near) == (i == 0)
            assert near & CELLS == {v for j, v in enumerate(path) if abs(j-i) == 1}
            assert near <= FEEDERS | CELLS | {a.sink}
    stock = a.active.astype(A["np"].int32)
    for h in FEEDERS:
        stock[h] += 864-287*sum(v in FEEDERS for v in a.near[h])
    assert int(a.stock.sum()-stock.sum()) == 116
    return stock


def capture():
    for seed in (49223, 49811):
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
            base = prepare(a)
            roster = {h: [a.near[h].tolist(), a.priority[h].tolist()]
                      for h in FEEDERS | CELLS}
            trials = []
            for extra in G["STARTS"]:
                stock = base.copy()
                for h in extra:
                    stock[h] += 1
                stock[0] += 116-len(extra)
                assert a.stock.sum() == stock.sum() == 10200
                start = replace(a, stock=stock)
                bank = A["Settlement"](start).advance()
                other = A["Settlement"](start).advance(reverse=True)
                assert bank.settled and other.settled
                assert bank.fingerprint() == other.fingerprint()
                words = {h: bytes(bank.words(h)[:1800]).hex() for h in roster}
                trials.append(dict(digest=bank.fingerprint(), words=words, extra=extra))
            print(seed, flip, len(trials), flush=True)
            yield dict(seed=seed, reverse=flip, roster=roster, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "source.json.gz", list(capture()), bool(sys.argv[1:]))
