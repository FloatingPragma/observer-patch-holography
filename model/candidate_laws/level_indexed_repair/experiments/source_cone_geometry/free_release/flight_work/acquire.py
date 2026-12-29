"""Buy each signed outlet separately before and after a freely travelling payment."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
RETURN = (HERE.parents[2] / "particle_identification/propagation/ordinary_front/single_issue"
          / "absorbers/recombine/circulation/natural/return_clock")
BENCH = run_path(str(RETURN / "acquire.py"))
BASE, C = BENCH["BASE"], BENCH["C"]
PAYER, PARTNER = 3432, 3621


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def solitary(opening):
    bank = BASE["Settlement"](opening)
    total = int(opening.stock.sum() - opening.active.sum())
    capacity = int(((opening.near == opening.sink) & opening.active[:, None]).sum())
    while total - int(bank.stock[-1]) > 1:
        bank.advance(limit=max(1, (total - int(bank.stock[-1]) - 2) // capacity))
    assert total - int(bank.stock[-1]) == 1
    return bank


def issue(bank, u):
    old = int(bank.debit[u])
    while bank.debit[u] == old:
        bank.advance(limit=1)
        assert not bank.settled
    sent = int(bank.words(u)[-1])
    v = int(bank.near[u, sent % 8])
    if v == bank.a.sink:
        return [u, None, sent, None, int(bank.debit[u]), None]
    return [u, v, sent, int(bank.words(v)[-1]), int(bank.debit[u]), int(bank.credit[v])]


def bids(bank, u, compact):
    result = []
    for extra in range(4):
        # Only this bidder can issue in the challenge. No neighbour forwards a unit.
        copy = C["reserve"](bank, [u] * 3)
        C["admit"](copy, [u] * extra, limit=0)
        payments = []
        for _ in range(5):
            entry = BASE["pay"](copy, u)
            if entry is None:
                break
            payments.append(compact(entry))
        else:
            raise AssertionError("Work challenge failed to exhaust the budget")
        result.append(payments)
    return result


def acquire():
    opening = BASE["prepare"](202, seed=1480)
    index = {BASE["name"](opening, i): i for i in range(opening.sink)}
    prior = load(RETURN / "books.json.gz")
    earlier = BENCH["LAB"]["load"](BENCH["LAB"]["ENSEMBLE"])["1480"]["lastWalk"]

    def compact(ticket):
        u, v, *tail = ticket
        return [index[u], index.get(v), *tail]

    def move(bank, expected):
        assert issue(bank, expected[0]) == expected

    bank = solitary(opening)
    for entry in earlier[:325]:
        move(bank, compact(entry))

    results, ports = {}, {}
    for arm, old in prior["arms"].items():
        pilot = old["pilot"]
        grant = [] if not pilot else [pilot[0][0]]
        child = C["reserve"](bank, grant)
        C["admit"](child, grant, limit=0)
        for ticket in pilot:
            assert compact(BASE["pay"](child, ticket[0])) == ticket
        path = old["science"]
        i, = [n for n, t in enumerate(path)
              if t[:2] == [PAYER, PARTNER] and n and path[n-1][5] == 1381]
        for ticket in path[:i]:
            move(child, ticket)
        samples = []
        for step in range(2):
            if step:
                move(child, path[i])
            samples.append({str(h): bids(child, h, compact) for h in (PAYER, PARTNER)})
        j = next(k for k in range(i+1, len(path)) if path[k][:2] == [PARTNER, PAYER])
        for ticket in path[i+1:j+1]:
            move(child, ticket)
        results[arm] = dict(interval=path[i:j+1], samples=samples)
        for sample in samples:
            for book in sample.values():
                for trial in book:
                    for u, v, *_ in trial:
                        for h in (u, v):
                            ports[str(h)] = [
                                [int(n) for n in opening.near[h]],
                                [int(n) for n in opening.priority[h] if n >= 0],
                            ]
    return dict(arms=results, ports=ports)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if args.record:
        tmp = archive.with_suffix(".tmp")
        tmp.write_bytes(gzip.compress(raw, mtime=0))
        tmp.replace(archive)
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Three matched return preparations, both endpoints, and four bid levels verified.")
