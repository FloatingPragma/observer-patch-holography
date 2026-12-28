"""Run ordinary service from a single opening through full clearance."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[5])]
from engine import Settlement, prepare
from reference import run
from mount import LEVELS, MARKED, channels, mount, settings, preparation


def acquire(a, near, layout, family, reverse):
    touched = set()
    trials = []
    for setting in settings(family):
        stocks, target, muted = preparation(layout, setting)
        stock = np.zeros_like(a.stock)
        hand, mask = a.hand.copy(), a.mask.copy()
        for u, n in stocks.items():
            stock[u] = n
        for u, v in target.items():
            hand[u] = near[u].index(v)
        for u in muted:
            mask[u] = 0

        opening = replace(a, stock=stock, hand=hand, mask=mask)
        b = Settlement(opening).advance(reverse=reverse)
        assert b.settled
        # Check independent scalar execution for the extreme settings.
        if setting in (("full", 1, 0, 0, 0), ("full", 1, 2, 2, 31)):
            for name, value in run(opening).items():
                assert np.array_equal(getattr(b, name), value), name

        sites = list(map(int, np.flatnonzero(b.credit + b.debit)))
        touched.update(stocks)
        touched.update(sites)
        tickets = [[u, b.words(u).tobytes().hex()] for u in sites]
        if family == "marked":
            x, paths, _ = layout
            # Only these opening readings enter enrollment. No settings from
            # the two selectable returns are sent to the receiver.
            def first(u):
                return next(b.journal(u))

            gate = first(x[16])
            roster = channels(x, paths)
            tags = [[first(u)["labels"] for u in roster[k]] for k in "SAB"]
            checks = [gate["stock"], gate["hand"], first(x[9])["stock"],
                      first(x[35])["stock"], tags]
            trials.append([checks, tickets])
        else:
            trials.append(tickets)
    return trials, touched


def experiment(level, family):
    pair = family != "single"
    if family == "marked":
        face, placement = MARKED[level]
        faces = [face]
    else:
        placement = 1
        faces = range(20) if pair and level != 202 else [0]
    arms = [prepare(level, placement, seed=1499, stock=1, reverse_priority=rev)
            for rev in (False, True)]
    a = arms[0]
    near = a.near.tolist()
    rows = {}
    seen = set()
    for face in faces:
        centre = 2 * face * 4**level
        try:
            layout = mount(level, centre, near, a.sink, pair)
        except ValueError:
            if family != "corners":
                raise
            continue
        rows[face] = []
        for rev, opening in enumerate(arms):
            trials, touched = acquire(opening, near, layout, family, bool(rev))
            rows[face].append(trials)
            seen.update(touched)
    assert rows
    sites = {
        h: [near[h], int(a.hand[h]), int(a.mask[h]), a.address(h)] for h in sorted(seen)
    }
    print(level, family, len(rows), sum(len(t) for r in rows.values() for t in r), flush=True)
    return dict(level=level, family=family, sink=a.sink, sites=sites, cases=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", action="store_true", help="Write a new file once")
    args = parser.parse_args()
    groups = [experiment(level, family) for family in ("marked", "corners", "single")
              for level in (MARKED if family == "marked" else LEVELS)]
    data = json.dumps(groups, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "readings.json.gz"
    if args.capture:
        with file.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(file.read_bytes()) == data
    print("Uncompressed SHA256", sha256(data).hexdigest())


if __name__ == "__main__":
    main()
