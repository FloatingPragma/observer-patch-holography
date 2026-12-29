"""Return a paid question through the final contact of a matched arrival."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
METER = run_path(str(HERE.parent / "read.py"))
BENCH, S, SERVICE = LAB["BENCH"], LAB["S"], LAB["SERVICE"]


def enroll(a):
    # Select by the measured science receipt and catcher gate, before any return.
    runs = a["runs"]["equal"]
    dec = {
        k: METER["decode"](a["books"][k], a["chart"], (1, 1, 1), a["span"])
        for k in set(runs)
    }
    for v in (0, 2, 4):
        sources = sorted({0, 2, 4} - {v})
        for k in range(320):
            if all(dec[runs[3 * k + s // 2]][1].get(v) == 3 for s in sources):
                yield v, k, sources


def acquire(level, width=4):
    with gzip.open(HERE.parent / f"level{level}.json.gz") as f:
        archive = json.load(f)
    if level == 1:
        mesh = BENCH["SMALL"]["prepare"](1, placement=1, stock=1)
        ids = {j: j for j in range(mesh.sink)}
    else:
        mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](width)
    names, chart = archive["names"], archive["chart"]
    loc = [ids[u] for u in names]
    ring = loc[:6]
    stock = np.zeros_like(mesh.stock)
    stock[loc[:15]] = 1
    mesh = replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    trees = METER["SINGLE"]["roots"]()
    out = {}
    for v, k, sources in enroll(archive):
        w = (v - 1) % 6
        catcher, motor, seller = 6 + v, 12 + v // 2, 6 + w
        hand = np.zeros_like(mesh.hand)
        for i, h in enumerate(trees[k]):
            hand[loc[i]] = (chart[i][0].index((i - 1) % 6) + h) % 3
        for a, b in ((motor, catcher), (catcher, v), (seller, w)):
            hand[loc[a]] = chart[a][0].index(b)
        cold = S.Settlement(replace(mesh, hand=hand)).advance()
        assert cold.settled and not (cold.debit + cold.credit).any()
        for src in sources:
            for arm in ("original", "short", "no_query"):
                near = src == (v - 2) % 6
                delay, entry = (
                    ((1, w) if near else (2, v)) if arm == "short" else (0, src)
                )
                b = S.reserve(cold, {loc[motor]: 15, loc[entry]: 1, loc[seller]: 1})

                def pay(j):
                    assert b.stock[loc[j]] > 1 and SERVICE["mounted"](b, [loc[j]]) == 0

                def turn():
                    for _ in range(3):
                        pay(motor)

                def tapes():
                    return tuple(b.words(j).tobytes().hex() for j in loc)

                S.advance_reserved(b, {loc[motor]: 15}, limit=0)
                turn()
                assert (
                    b.credit[loc[catcher]] == 1
                    and not (b.debit[ring] + b.credit[ring]).any()
                )
                for step in range(3):
                    if step == delay:
                        S.advance_reserved(b, {loc[entry]: 1}, limit=0)
                    turn()
                    active = [i for i in range(6) if b.stock[loc[i]] > 1]
                    if step >= delay:
                        (j,) = active
                        pay(j)
                    else:
                        assert not active
                assert b.credit[loc[catcher]] == 5 and all(
                    b.stock[j] == 1 for j in ring
                )
                start = tapes()
                if arm != "no_query":
                    for j in (catcher, v, w):
                        pay(j)
                before_sale = tapes()
                offer = SERVICE["mounted"](b, [loc[seller]])
                assert offer in (0, 8)
                price = int(offer == 8)
                if price:
                    S.advance_reserved(b, {loc[seller]: 1}, limit=0)
                    pay(seller)
                turn()
                assert b.credit[loc[catcher]] == 6
                end = tapes()
                assert sum(len(word) for word in end) == 2 * int(
                    (b.debit + b.credit).sum()
                )
                out[f"{v}/{k}/{src}/{arm}"] = dict(
                    entry=entry,
                    delay=delay,
                    before=start,
                    query=[
                        p[len(s) :] for p, s in zip(before_sale, start, strict=True)
                    ],
                    sale=[p[len(s) :] for p, s in zip(end, before_sale, strict=True)],
                    price=price,
                )
    assert len(out) == 36
    return dict(names=names, chart=chart, runs=out)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing receipts.")
    for level in (1, 202):
        data = acquire(level)
        if level == 202:
            assert data == acquire(202, 6)
        raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        path = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print("Verified 36 return enquiries and controls at level", level)
