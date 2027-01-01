"""Two disjoint local pairs, four paths and two supply controls."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "design.py"))
A = run_path(str(HERE.parents[1] / "acquire.py"))


def budget(a, drop, t=G["TURNS"]):
    assert A["VERSION"] == "level_indexed_repair/0.1"
    arms, supply = G["ARMS"], G["SUPPLY"]
    for path in arms:
        for i, u in enumerate(path):
            near = set(a.near[u])
            assert (a.sink in near) == (i == 0)
            assert near - supply - {a.sink} == {v for j, v in enumerate(path) if abs(j-i) == 1}
    for path in G["ROUTES"]:
        assert all(v in a.near[u] for u, v in zip(path, path[1:]))
    assert set(a.near[214]) & (supply | G["SITES"]) == {211}
    regular = supply-{32}
    inputs = {v: sum(w in regular for w in a.near[v]) for v in G["SITES"] | {32}}
    assert inputs[32] == 2 and len(regular) == 17
    stock = a.active.astype(A["np"].int32)
    for h in regular:
        credit = sum(t-1 if v in regular else (t-2)*inputs.get(v, 0)//3 for v in a.near[h])
        stock[h] += 3*t-credit
    stock[32] += 3*t-2*(t-1)
    if t == G["TURNS"]:
        assert a.stock.sum()-stock.sum() == 166
    if drop is not None:
        stock[drop] = 1
    return stock


def shortest(a):
    """Check that the archive contains every route tying the fastest contact path."""
    start, finish = G["ENDS"]
    for u, neighbours in enumerate(a.near):
        if not a.active[u]:
            continue
        for v in neighbours:
            if v != a.sink:
                assert a.active[v] and u in a.near[v]
                assert u % 2 != v % 2
    paths = {(start,)}
    for _ in range(len(G["MAIN"])-1):
        assert all(p[-1] != finish for p in paths)
        paths = {p+(int(v),) for p in paths for v in a.near[p[-1]]
                 if v != a.sink and v not in p}
    assert {p for p in paths if p[-1] == finish} == {G["MAIN"]}


def capture():
    for seed in G["SEEDS"]:
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
            shortest(a)
            contacts = {h: [a.near[h].tolist(), a.priority[h].tolist()]
                        for h in G["SITES"] | G["SUPPLY"]}
            trials = []
            for drop, extra in G["CASES"]:
                stock = budget(a, drop)
                for u in extra:
                    stock[u] += 1
                stock[0] += int(a.stock.sum()-stock.sum())
                assert stock[0] > 0 and stock.sum() == 10200
                start = replace(a, stock=stock)
                bank = A["Settlement"](start).advance()
                other = A["Settlement"](start).advance(reverse=True)
                assert bank.settled and other.settled and bank.fingerprint() == other.fingerprint()
                words = {h: bytes(bank.words(h)[:6*G["TURNS"]]).hex() for h in contacts}
                trials.append(dict(drop=drop, extra=extra, digest=bank.fingerprint(), words=words))
            print(seed, flip, len(trials), flush=True)
            yield dict(seed=seed, reverse=flip, contacts=contacts, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "echoes.json.gz", list(capture()), bool(sys.argv[1:]))
