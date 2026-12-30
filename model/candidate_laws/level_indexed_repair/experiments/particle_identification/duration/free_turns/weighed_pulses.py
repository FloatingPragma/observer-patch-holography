"""Separate calibration releases around both ends of the weighed B flight."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from random import Random
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "bond.py"))
P, N, K = B["P"], B["N"], B["K"]


def collar(radius):
    inside = {N, K}
    for _ in range(radius):
        inside |= {v for u in inside for v in P.chart(u)}
    return inside


def releases(radius, reverse, seeds):
    sites = sorted(collar(8))
    assert len(sites) == 122 and all(not P.drain(u // 2) for u in sites)
    base = P.native_map(collar(radius))
    names = {2*j+i: 2*h+i for j, h in enumerate(base.names) for i in (0, 1)}
    ids = {h: j for j, h in names.items()}
    for seed in seeds:
        stock = np.zeros_like(base.stock)
        hand = base.hand.copy()
        rng = Random(seed)
        for u in sites:
            stock[ids[u]] = 1 + int(4*rng.random())
            hand[ids[u]] = rng.randrange(3)
        opening = replace(base, stock=stock, hand=hand, mask=np.zeros_like(base.mask))
        run = P.Settlement(opening).advance(reverse=reverse)
        assert run.settled
        books, chart = {}, {}
        for j in np.flatnonzero(run.credit[:-1] + run.debit[:-1]):
            u = names[j]
            ports = [names.get(int(v), -1) for v in base.near[j]]
            order = [names.get(int(v), -1) for v in base.priority[j]]
            # Even a silent truncated edge could change a payer's slot.
            assert ports == [-1 if P.drain(v // 2) else v for v in P.chart(u)]
            assert order == sorted(ports, reverse=True)
            chart[str(u)] = [ports, order]
            books[str(u)] = run.words(j).tobytes().hex()
        yield seed, chart, books


def collect(seeds):
    chart, pulses = {}, {}
    for radius, reverse in ((24, False), (26, True)):
        for seed, local, books in releases(radius, reverse, seeds):
            for u, pair in local.items():
                assert chart.setdefault(u, pair) == pair
            assert pulses.setdefault(str(seed), books) == books
    return dict(chart=chart, pulses=pulses)


def main(record):
    data = collect(range(194, 215))
    path = HERE / "weighed_pulses.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(len(data["chart"]), path.stat().st_size, sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    main(parser.parse_args().record)
