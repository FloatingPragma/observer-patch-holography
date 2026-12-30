"""Mount the two-ended instrument on the original B sale and open ordinary service."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "shells.py"))
LAB, SOURCE, FREE, N, K, P, OLD = (S[k] for k in ("LAB", "SOURCE", "FREE", "N", "K", "P", "OLD"))


def depths():
    dist = {N: 0, K: 0}
    for r in range(1, 10):
        for u in list(dist):
            if dist[u] == r-1:
                for v in P.chart(u):
                    dist.setdefault(v, r)
    assert min(r for u, r in dist.items() if P.drain(u//2)) == 9
    return dist


def base_at(width, priority):
    dist = depths()
    base, ids = LAB["REST"]["opening"](width, priority, "normal", True)
    hand = base.a.hand.copy()
    for u, r in dist.items():
        if 7 <= r <= 8:
            hand[ids[u]] = S["first"](u, dist)
    base = P.Settlement(replace(base.a, hand=hand)).advance()
    assert base.settled
    return base, ids, dist


def paid_source(base, ids, captures, arm, kind, load, reverse):
    bought, cap = LAB["restored"](base, ids, kind, load)
    assert cap == captures["singles"][arm]["capture"]
    source = SOURCE["copy"](bought)
    for u in captures["fill"]:
        source.funds(u, 1)
    assert SOURCE["settle"](source, reverse) == captures["singles"][arm]["paid"]
    return source


def extend(bank, jobs, dist, r):
    for u in sorted(v for v in dist if dist[v] == r):
        bank.face(u, P.chart(u)[S["first"](u, dist)], jobs)


def panel(width, priority, reverse, previous, captures):
    base, ids, dist = base_at(width, priority)
    runs, missing = {}, {}
    for arm, kind, load in (("flight", "flight", "B"), ("local", "local", "B"),
                            ("blank", "flight", "")):
        source = paid_source(base, ids, captures, arm, kind, load, reverse)
        for hold in ((0, N) if arm == "flight" else (0,)):
            before = previous["runs"][f"{arm}/{hold}/1"]
            bank = S["prepare"](source, before, hold)
            start = LAB["current"](bank)
            jobs = []
            for r in range(9):
                if r:
                    extend(bank, jobs, dist, r)
                if (arm == "flight" and not hold) or r == 8:
                    case = FREE["release"](bank, False, False, reverse)
                    assert not case.pop("setup")
                    runs[f"{arm}/{hold}/{r+1}"] = dict(
                        jobs=list(jobs), setup=bank.pages(start), **case)
            if arm == "flight" and not hold:
                added = sorted(u for op, u in jobs if op == "fill")
                for u in added:
                    fork = S["clone"](bank)
                    fork.park(u)
                    case = FREE["release"](fork, False, False, reverse)
                    assert case["sink"] == case["end_sink"] == runs["flight/0/9"]["sink"]+1
                    assert case["end"] == {v: 1 for v in runs["flight/0/9"]["residents"]}
                    missing[str(u)] = case["books"]
    return dict(runs=runs, missing=missing)


def main(record):
    load = SOURCE["READ"]["load"]
    previous = load(OLD / "books.json.gz")
    captures = load(OLD.parents[1] / "books.json.gz")
    data = {}
    for priority in (0, 1):
        for width, earlier in ((11, 3), (13, 5)):
            for reverse in (0, 1):
                key = f"{earlier}/{priority}/{reverse}"
                p = panel(width, priority, reverse, previous[key], captures[key])
                assert data.setdefault(str(priority), p) == p
    path = HERE / "bond.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(parser.parse_args().record)
