"""Capture three simultaneous path clocks, sharing only the supply apparatus."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "three_design.py"))
A = run_path(str(HERE.parents[1] / "acquire.py"))


def funding(a):
    assert A["VERSION"] == "level_indexed_repair/0.1"
    feeds, paths, turns = G["SUPPLIERS"], G["PATHS"], G["TURNS"]
    assert len(feeds) == 31 and not feeds.intersection(G["SITES"])
    for route in G["ROUTES"]:
        assert all(v in a.near[u] for u, v in zip(route, route[1:]))
    for path in paths:
        for i, u in enumerate(path):
            near = set(a.near[u])
            assert (a.sink in near) == (i == 0)
            assert near - feeds - {a.sink} == {v for j, v in enumerate(path) if abs(j-i) == 1}
    stock = a.active.astype(A["np"].int32)
    inputs = {v: sum(w in feeds for w in a.near[v]) for v in G["SITES"]}
    for h in feeds:
        stock[h] += 3*turns-sum(turns-1 if v in feeds else (turns-2)*inputs.get(v, 0)//3
                                for v in a.near[h])
    assert a.stock.sum()-stock.sum() == 38
    return stock


def capture():
    for seed, flip, cases in G["SETTINGS"]:
        a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
        base = funding(a)
        roster = {h: [a.near[h].tolist(), a.priority[h].tolist()]
                  for h in G["SUPPLIERS"].union(G["SITES"])}
        trials = []
        for extra in [*cases, G["HEADS"]]:
            stock = base.copy()
            stock[0] += 38-len(extra)
            for h in extra:
                stock[h] += 1
            assert stock.sum() == 10200
            start = replace(a, stock=stock)
            bank = A["Settlement"](start).advance()
            other = A["Settlement"](start).advance(reverse=True)
            assert bank.settled and other.settled and bank.fingerprint() == other.fingerprint()
            words = {h: bytes(bank.words(h)[:6*G["TURNS"]]).hex() for h in roster}
            trials.append(dict(extra=extra, digest=bank.fingerprint(), words=words))
        print(seed, flip, len(trials), flush=True)
        yield dict(seed=seed, reverse=flip, contacts=roster, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "three.json.gz", list(capture()), bool(sys.argv[1:]))
