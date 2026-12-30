"""Four single-surplus releases terminate on the very same 5 to Ada receipt."""

import argparse
import gzip
import json
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

PARENT = run_path(str(HERE.parent / "acquire.py"))
funded, original, observe, book = (
    PARENT[k] for k in ("funded", "original", "observe", "key_book")
)
FLIGHT = {
    6: (6, 21, 32, 25, 8, 5, 0),
    4: (4, 1, 10, 19, 16, 5, 0),
    12: (12, 15, 10, 19, 16, 5, 0),
    34: (34, 29, 30, 19, 16, 5, 0),
}


def commission(late, reverse, guide, uniform):
    a = prepare(0, placement=1, seed=6274, stock=1, reverse_priority=reverse)
    sides = {u: v for path in FLIGHT.values() for u, v in zip(path, path[1:])}
    sides.update({0: 11, 11: 0, 27: 24, 24: 9, 9: 6, 20: 23, 23: 34})
    hands = a.hand.copy()
    for u, v in sides.items():
        hands[u] = list(a.near[u]).index(v)
    stock = np.zeros_like(a.stock)
    stock[[u for path in FLIGHT.values() for u in path[1:-1]]] = 1
    stock[[24, 20, 23]] = 1
    stock[5] = int(guide is None)
    stock[9] = stock[27] = int(not late)
    mask = np.zeros_like(a.mask)
    mask[[9, 23, 24]] = 1
    mask[[20, 27]] = 2
    mask[list(FLIGHT)] = 4
    mask[[0, 5, 11]] = 7
    if uniform:
        mask[a.active] = 7
    b = Settlement(replace(a, stock=stock, mask=mask, hand=hands)).advance()
    opening = dict(
        stock=stock.tolist(),
        hand=hands.tolist(),
        mask=mask.tolist(),
        doors=a.near.tolist(),
        priority=a.priority.tolist(),
    )
    for u in ([24] * 3 if late else []) + [27, 9, 20, 23]:
        b = funded(b, u)
    assert all(
        original(b, u) == (None if uniform else [9, 1 + late]) for u in (9, 6, 4)
    )
    assert all(original(b, u) == (None if uniform else [23, 1]) for u in (23, 12, 34))
    assert all(original(b, u) is None for path in FLIGHT.values() for u in path[1:])
    if guide:
        b = funded(b, guide)
        assert b.stock[5] == 1 and original(b, 5) == original(b, guide)
    assert b.credit[0] == b.credit[11] == 0
    return b, opening


def panel(b):
    return {str(u): dict(**observe(b, u), journal=list(b.journal(u))) for u in (0, 11)}


def collect():
    configs = []
    for late in (False, True):
        for reverse in (False, True):
            for uniform, guide, pockets in (
                (False, None, (6, 4, 12, 34, 5)),
                (False, 12, (6, 5)),
                (False, 6, (4, 12, 34, 5)),
                (True, None, (6, 4, 12, 34, 5)),
            ):
                b, opening = commission(late, reverse, guide, uniform)
                trials = {}
                for donor in pockets:
                    caught = funded(b, donor)
                    assert caught.credit[0] == 1 and caught.stock[0] == 1
                    relay = funded(caught, 0)
                    assert relay.credit[11] == 1 and relay.stock[11] == 1
                    ret = reserve(relay, [11])
                    advance_reserved(ret, [11], limit=0)
                    for _ in range(2):
                        ret.advance(limit=1)
                        if ret.credit[0] == 2:
                            break
                    assert ret.credit[0] == 2 and ret.credit[11] == 1
                    trials[str(donor)] = dict(
                        caught=panel(caught),
                        forwarded=panel(relay),
                        returned=panel(ret),
                        witnesses=ret.witnesses(),
                        paid=book(ret),
                        funding=[
                            [u, v, list(n)] for (u, v), n in ret.funding_log.items()
                        ],
                    )
                configs.append(
                    dict(
                        uniform=uniform,
                        late=late,
                        reverse=reverse,
                        guide=guide,
                        opening=opening,
                        mount=book(b),
                        trials=trials,
                    )
                )
    return configs


if __name__ == "__main__":
    assert __debug__
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    data = collect()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "books.json.gz"
    if args.record:
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dst.read_bytes())
    print(sum(len(c["trials"]) for c in data), "ordinary releases and returns")
