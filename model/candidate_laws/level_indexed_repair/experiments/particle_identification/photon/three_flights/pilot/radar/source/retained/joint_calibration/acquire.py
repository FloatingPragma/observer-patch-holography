"""Run the original source preparations with paid pilots or independent ruler bids."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
reserve, advance = P["reserve"], P["advance"]
pages = P["P"]["pages"]


def prelude(parent, loc, h):
    """One full paid turn before the pilots start. Preserve every receipt."""
    if not h:
        return parent
    u, sink = loc[h], parent.a.sink
    grant = 4 - int(parent.stock[u])
    bank = reserve(parent, {u: grant + 1})
    advance(bank, {u: grant}, limit=0)
    while not bank.settled:
        count = int(bank.debit[u])
        advance(bank, limit=1)
        if bank.debit[u] > count:
            assert bank.debit[u] - count == 3
            for v in bank.a.near[u]:
                assert v != sink and bank.stock[v] > 0
                bank.stock[v] -= 1
            bank.stock[u] = parent.stock[u]
            bank.stock[sink] += grant
    assert (bank.stock[:sink] == parent.stock[:sink]).all()
    assert (bank.hand == parent.hand).all()
    return bank


def clocked(parent, loc, launch, span, marker=False):
    # Both motors buy complete three-door turns. Keep one spare reservation
    # for the native continuation check. It never enters service.
    a, b = loc[1930], loc[167]
    assert parent.stock[a] == 0 and parent.stock[b] == 1
    budget = {a: 3 * 8 + 1, b: 3 * span}
    if marker:
        c = loc[1935]
        assert parent.stock[c] == 0
        budget[c] = 4
    bank = reserve(parent, {**budget, a: budget[a] + 1})
    advance(bank, budget, limit=0)
    turns = {a: 0, b: 0}
    live = {a: 8, b: span}
    if marker:
        turns[c], live[c] = 0, 1
    sink = bank.a.sink
    while not bank.settled:
        debit = {u: int(bank.debit[u]) for u in live}
        credit = int(bank.credit[b])
        advance(bank, limit=1)
        # The clock loads go into the counter bins at delivery, before
        # further service. Pass just one pilot payment on the release arm.
        for u in tuple(live):
            count = int(bank.debit[u]) - debit[u]
            if not count:
                continue
            assert count == 3 and turns[u] < live[u]
            turns[u] += 1
            for v in bank.a.near[u]:
                assert v != sink and bank.stock[v] > 0
                if u == a and v == loc[1947] and turns[u] == launch:
                    continue
                bank.stock[v] -= 1
                bank.stock[sink] += 1
            if turns[u] == live[u]:
                if u != b:
                    assert bank.stock[u] == 1
                    bank.stock[u] -= 1
                    bank.stock[sink] += 1
                del live[u]
        if b in live and bank.credit[b] > credit:
            # The first intake at 167 returns all unused pilot grants.
            unused = 3 * (span - turns[b])
            assert bank.stock[b] == unused + 2
            bank.stock[b] -= unused
            bank.stock[sink] += unused
            del live[b]
    assert not live and turns[a] == 8
    assert bank.stock[sink] - parent.stock[sink] == sum(budget.values()) - bool(launch)
    assert bank.stock.sum() == parent.stock.sum() + sum(budget.values())
    return pages(bank, loc)


def survey(parent, loc, path, before):
    shots = {}
    for h in path:
        for dose in (48, 96):
            grant = {loc[h]: dose}
            child = reserve(parent, grant)
            advance(child, grant)
            assert child.settled and not child.stock[child.a.sink]
            books = pages(child, loc)
            assert all(books[x].startswith(s) for x, s in before.items())
            shots[f"{h}/{dose}"] = {
                x: s[len(before.get(x, "")) :]
                for x, s in books.items()
                if s != before.get(x, "")
            }
    return shots


def acquire(width, phase=False):
    mesh, loc = P["apparatus"](width)
    ref, _, _ = P["design"]["find"]()
    results = {}
    for (sector, sense), science in P["design"]["base"].items():
        for form in ("vacant", "direct", "routed", "diverted"):
            bank = P["prepare"](mesh, loc, science, form)
            before = pages(bank, loc)
            if phase:
                for h in (0, 1930, 167):
                    start = prelude(bank, loc, h)
                    results[f"{sector}/{sense}/{form}/{h}"] = {
                        "start": pages(start, loc),
                        "trials": {
                            str(k): clocked(start, loc, k, 24, True) for k in (2, 5)
                        },
                    }
                continue
            trials = {
                f"{k}/{span}": clocked(bank, loc, k, span)
                for k, span in ((2, 24), (5, 24), (0, 24), (5, 6))
            }
            path = [1947] + (ref if before else science)
            results[f"{sector}/{sense}/{form}"] = {
                "formation": before,
                "trials": trials,
                "ruler": survey(bank, loc, path, before),
            }
    return results


if __name__ == "__main__":
    phase = "--phase" in sys.argv
    if phase:
        sys.argv.remove("--phase")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    data = acquire(12, phase)
    assert data == acquire(13, phase)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("phase.json.gz" if phase else "books.json.gz")
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(len(data), "preparations matched on both collars in", path.name)
