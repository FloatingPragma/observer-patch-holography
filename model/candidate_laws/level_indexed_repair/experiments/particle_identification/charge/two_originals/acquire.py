"""Two separately released originals meet on Ada and Bea's ordinary contacts."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

# After the writers split their pages, the two grants take physically disjoint paths.
NEXT = {
    0: 11,
    11: 0,
    3: 0,
    14: 11,
    6: 3,
    12: 3,
    4: 1,
    1: 2,
    2: 13,
    13: 14,
    34: 29,
    29: 14,
    27: 24,
    24: 9,
    9: 6,
    20: 23,
    23: 34,
}


def original(b, u):
    v = int(b.page[u, 0])
    if v:
        credit, code = divmod(v, 2**32)
        return [code - 1, credit]


def observe(b, u):
    return dict(
        words=b.words(u).tobytes().hex(),
        page=original(b, u),
        credit=int(b.credit[u]),
        debit=int(b.debit[u]),
        stock=int(b.stock[u]),
        hand=int(b.hand[u]),
    )


def funded(b, u, count=1, *, response=False):
    child = reserve(b, {u: count})
    advance_reserved(child, {u: count}, limit=0 if response else -1)
    if response:
        for _ in range(6):
            child.advance(limit=1)
            if child.credit[0] == 2:
                break
        assert child.credit[0] == child.credit[11] == 2
    else:
        assert child.settled
    return child


def commission(late, guide, reverse):
    a = prepare(0, placement=1, seed=6274, stock=1, reverse_priority=reverse)
    assert a.bea == 11
    hands = a.hand.copy()
    for u, v in NEXT.items():
        hands[u] = list(a.near[u]).index(v)
    stock = np.zeros_like(a.stock)
    stock[[1, 2, 13, 29, 14, 24, 20, 23]] = 1
    stock[3] = int(guide is None)
    stock[9] = stock[27] = int(not late)
    mask = np.zeros_like(a.mask)
    mask[[9, 23, 24]] = 1
    mask[[20, 27]] = 2
    mask[[6, 4, 12, 34]] = 4
    mask[[3, 14, 0, 11]] = 7
    base = Settlement(replace(a, stock=stock, mask=mask, hand=hands)).advance()
    b = base
    if late:
        for _ in range(3):
            b = funded(b, 24)
        assert original(b, 9) is None and b.credit[9] == 1
    for u in (27, 9, 20, 23):
        b = funded(b, u)
    for writer, pockets, credit in ((9, (6, 4), 1 + late), (23, (12, 34), 1)):
        for u in (writer, *pockets):
            assert original(b, u) == [writer, credit] and b.stock[u] == 1
    assert all(original(b, u) is None for u in (3, 14, 0, 11))
    if guide is not None:
        b = funded(b, guide)
        assert b.stock[3] == 1 and original(b, 3) == original(b, guide)
    return b, base


def key_book(b):
    out = {}
    for u in range(38):
        if b.credit[u] + b.debit[u]:
            out[str(u)] = dict(words=b.words(u).tobytes().hex(), page=original(b, u))
    return out


def trial(start, science, probe, inverted):
    flights = [science, probe] if not inverted else [probe, science]
    b = start
    for donor in flights:
        b = funded(b, donor)
    at_cut = {str(u): observe(b, u) for u in (0, 11)}
    assert b.credit[0] == b.credit[11] == 1
    final = funded(b, 0, response=True)
    contact = {str(u): list(final.journal(u)) for u in (0, 11)}
    return dict(
        cut=at_cut,
        after={str(u): observe(final, u) for u in (0, 11)},
        direct=contact,
        sourceBooks=key_book(final),
        funding=[
            [u, when, list(counts)] for (u, when), counts in final.funding_log.items()
        ],
    )


def collect():
    out = []
    for late in (False, True):
        for reverse in (False, True):
            for guide in (None, 6, 12):
                b, base = commission(late, guide, reverse)
                deck = []
                for science in (6, 12, 3):
                    if science == guide:
                        continue
                    for probe in (4, 34, 14):
                        for inverted in (False, True):
                            deck.append(
                                dict(
                                    science=science,
                                    probe=probe,
                                    probeFirst=inverted,
                                    report=trial(b, science, probe, inverted),
                                )
                            )
                out.append(
                    dict(
                        late=late,
                        reverse=reverse,
                        guide=guide,
                        mount=key_book(b),
                        opening=dict(
                            stock=base.a.stock.tolist(),
                            hand=base.a.hand.tolist(),
                            mask=base.a.mask.tolist(),
                            doors=base.a.near.tolist(),
                            priority=base.a.priority.tolist(),
                        ),
                        trials=deck,
                    )
                )
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    assert __debug__
    data = collect()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "books.json.gz"
    if args.record:
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dst.read_bytes())
    print(sum(len(k["trials"]) for k in data), "complete two-source experiments")
