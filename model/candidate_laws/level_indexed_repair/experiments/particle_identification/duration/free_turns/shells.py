"""Spend the original B grant on the larger instrument with ordinary service."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OLD = (HERE.parents[1] / "energy/rest_pair/outlet_calibration"
       / "reciprocal_bonds/extended_pickup/clock/free_return")
FREE = run_path(str(OLD / "acquire.py"))
SOURCE, LAB, N, K = (FREE[k] for k in ("SOURCE", "LAB", "N", "K"))
P, METER = LAB["P"], LAB["METER"]


def layers():
    dist = {N: 0}
    for r in range(1, 12):
        for u in list(dist):
            if dist[u] == r-1:
                for v in P.chart(u):
                    dist.setdefault(v, r)
    assert [u for u, r in dist.items() if r <= 10 and P.drain(u//2)] == [33358365]
    assert dist[33358365] == 10
    return dist


def first(u, dist):
    doors = P.chart(u)
    parent = [dist[v] < dist[u] for v in doors]
    return next(i for i in range(3) if parent[i] and (all(parent) or not parent[i-1]))


def clone(lab):
    return METER["Lab"](METER["clone"](lab.b, lab.ids, space=128, roster=lab.ids), lab.ids)


def prepare(lab, reference, hold):
    bank = clone(lab)
    if hold:
        bank.park(N)
    start = LAB["current"](bank)
    bank.funds(K, 2)
    for _ in range(2):
        bank.command([bank.ids[K]])
        v = bank.ticket(K)[1]
        assert v != N
        bank.park(v)
    assert bank.pages(start) == reference["setup"]
    assert bank.price_state(map(int, reference["residents"])) == reference["residents"]
    cuts = {str(bank.names[int(i)]): int(n)
            for i, n in enumerate(LAB["current"](bank)[:-1]) if n}
    assert cuts == reference["cuts"]
    return bank


def commission(bank, dist, radius, aligned, reverse, vacancy):
    buyer = clone(bank)
    jobs = []
    cut = LAB["current"](buyer)
    for u, r in sorted(dist.items()):
        if not 0 < r <= radius or u == vacancy or P.drain(u//2):
            continue
        if aligned:
            buyer.face(u, P.chart(u)[first(u, dist)], jobs)
        elif not buyer.b.stock[buyer.ids[u]]:
            buyer.funds(u, 1)
            jobs.append(["fill", u])
    setup = buyer.pages(cut)
    trial = FREE["release"](buyer, False, False, reverse)
    assert set(map(int, trial["residents"])) == {
        u for u, r in dist.items() if r <= radius and u != vacancy and not P.drain(u//2)
    }
    assert not trial.pop("setup")
    return dict(jobs=jobs, setup=setup, **trial)


def panel(width, priority, reverse, previous, captures, limit):
    dist = layers()
    base, ids = LAB["REST"]["opening"](width, priority, "normal", True)
    hand = base.a.hand.copy()
    # These stations did not participate in the original experiment. Set
    # their doors at opening, before any admission, including near the sink.
    for u, r in dist.items():
        if 8 <= r <= (10 if limit else 9) and not P.drain(u//2):
            hand[ids[u]] = first(u, dist)
    base = P.Settlement(replace(base.a, hand=hand)).advance()
    assert base.settled
    names = {i: u for u, i in ids.items()}
    chart = {str(u): [list(P.chart(u)), [names.get(int(v)) for v in base.priority[ids[u]]]]
             for u, r in dist.items() if r <= (11 if limit else 10)}
    for u, r in dist.items():
        if r < (11 if limit else 10) and not P.drain(u//2):
            assert [names.get(int(v)) for v in base.near[ids[u]]] == [
                None if P.drain(v//2) else v for v in P.chart(u)]
    runs = {}
    for arm, kind, load in (("blank", "flight", ""), ("flight", "flight", "B"),
                            ("local", "local", "B")):
        source, capture = LAB["restored"](base, ids, kind, load)
        old = captures["singles"][arm]
        assert capture == old["capture"]
        lab = SOURCE["copy"](source)
        for u in captures["fill"]:
            lab.funds(u, 1)
        assert SOURCE["settle"](lab, reverse) == old["paid"]
        for hold in ((0, N) if arm == "flight" else (0,)):
            before = previous["runs"][f"{arm}/{hold}/1"]
            bank = prepare(lab, before, hold)
            if limit:
                runs[f"{arm}/{hold}/10/inward"] = commission(bank, dist, 10, True, reverse, None)
                if arm == "flight" and not hold:
                    for v, r in sorted(dist.items()):
                        if r == 8:
                            runs[f"omit/{v}"] = commission(bank, dist, 10, True, reverse, v)
            else:
                for r in (7, 8, 9):
                    for mode in ("original", "inward"):
                        runs[f"{arm}/{hold}/{r}/{mode}"] = commission(
                            bank, dist, r, mode == "inward", reverse, None)
    return dict(chart=chart, runs=runs)


def main(record, limit):
    load = SOURCE["READ"]["load"]
    previous = load(OLD / "books.json.gz")
    captures = load(OLD.parents[1] / "books.json.gz")
    data = {}
    for priority in (0, 1):
        for width, earlier in ((11, 3), (13, 5)):
            for reverse in (0, 1):
                key = f"{earlier}/{priority}/{reverse}"
                p = panel(width, priority, reverse, previous[key], captures[key], limit)
                assert data.setdefault(str(priority), p) == p
    path = HERE / ("edge.json.gz" if limit else "shells.json.gz")
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(args.record, args.limit)
