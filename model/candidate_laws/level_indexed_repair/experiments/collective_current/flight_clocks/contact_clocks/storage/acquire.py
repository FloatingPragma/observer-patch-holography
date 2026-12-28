"""A single prepared stock and hand vector. All further payments are ordinary."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from engine import Settlement, prepare
from reference import run


def opening(chart, ticks, via46, via42, arm):
    hand = chart.hand.copy()
    for u, v in {
        18: 7, 7: 0, 0: 5, 5: 12, 14: 5, 3: 0,
        12: (5, 27, 25)[ticks - 1], 27: 46 if via46 else 12, 46: 27,
        25: 42 if via42 else 12, 42: 25,
    }.items():
        hand[u] = list(chart.near[u]).index(v)
    stock = chart.stock.copy()
    if arm == "calibration":
        stock[chart.active] = 6
    else:
        stock[[7, 16]] = 0
        if arm == "vacant":
            stock[3] = 2
        else:
            assert arm in ("full", "short")
            stock[[9, 35]] = 0
            stock[18] = 5 if arm == "full" else 4
    return replace(chart, hand=hand, stock=stock)


def settle(a):
    s = Settlement(a).advance()
    assert s.settled
    assert Settlement(a).advance(reverse=True).fingerprint() == s.fingerprint()
    return s


def expose(a):
    bank = settle(a)
    for name, value in run(a).items():
        assert np.array_equal(getattr(bank, name), value), name
    sites = {}
    for h in map(int, np.flatnonzero(bank.credit + bank.debit)):
        sites[str(h)] = dict(
            stock=int(a.stock[h]), hand=int(a.hand[h]), mask=int(a.mask[h]),
            words=bank.words(h).tobytes().hex(),
        )
    return dict(sites=sites, fingerprint=bank.fingerprint(),
                journals={str(u): list(bank.journal(u)) for u in (0, 5, 7, 16)})


def calibrate(a, roster):
    bank = settle(a)
    rows = {}
    for h in roster:
        # Keep the first two intakes and the three issues following each.
        n = 0
        paying = True
        cut = 0
        for word in bank.words(h):
            if word & 7 >= 3:
                if paying:
                    n += 1
                if n == 3:
                    break
                paying = False
            else:
                paying = True
            cut += 1
        assert n == 3
        rows[str(h)] = bank.words(h)[:cut].tobytes().hex()
    return dict(fingerprint=bank.fingerprint(), words=rows)


def acquire():
    for reverse in (False, True):
        for placement, mute in ((1, False), (709606, False), (709606, True)):
            a = prepare(202, placement, seed=1499, stock=1,
                        reverse_priority=reverse, mute_fifth=mute)
            roster = {h: dict(near=a.near[h].tolist(), priority=a.priority[h].tolist())
                      for h in (0, 3, 5, 7, 9, 12, 14, 16, 18, 25, 27, 35, 42, 46)}
            shots = []
            for ticks in (1, 2, 3):
                for left in (False, True):
                    for right in (False, True):
                        def at(arm):
                            return opening(a, ticks, left, right, arm)

                        shots.append(dict(
                            ticks=ticks, via46=left, via42=right,
                            calibration=calibrate(at("calibration"), roster),
                            **{arm: expose(at(arm)) for arm in ("full", "short", "vacant")},
                        ))
            print(reverse, placement, mute, len(shots), flush=True)
            yield dict(reverse=reverse, placement=placement, mute=mute, sources=a.sources,
                       roster={str(h): row for h, row in roster.items()}, shots=shots)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", action="store_true", help="Write a new file once")
    args = parser.parse_args()
    raw = json.dumps(list(acquire()), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if args.capture:
        with file.open("xb") as handle:
            handle.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Uncompressed SHA256", sha256(raw).hexdigest())
