"""Native, unmodified service. Store local tickets through settlement for every release."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
from continuation import reserve, advance_reserved  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402
from layout import CASES, CHART, DATA, PAIRS, SITES, paths, point, proposals  # noqa: E402


def books(bank, cut):
    return {
        str(u): bank.words(u)[int(cut[u]) :].tobytes().hex()
        for u in SITES
        if bank.credit[u] + bank.debit[u] > cut[u]
    }


def exposure(a, terminals, hands, batches, bit, reverse):
    s, *ends = terminals
    stock, hand, mask = a.stock.copy(), a.hand.copy(), a.mask * 0
    stock[ends] = 0
    for u in SITES:
        hand[u] = hands.get(u, next(k for k, v in enumerate(CHART[u]) if v is not None))
    mask[s] = bit
    for u in batches[0]:
        stock[u] += 1
    bank = Settlement(replace(a, stock=stock, hand=hand, mask=mask))
    start = bank.credit + bank.debit
    bank.advance(reverse=reverse)
    pages = [books(bank, start)]
    for grant in batches[1:]:
        cut = bank.credit + bank.debit
        bank = reserve(bank, grant)
        advance_reserved(bank, grant, reverse=reverse)
        pages.append(books(bank, cut))
    assert bank.settled
    bids = {}
    if len(ends) == 2:
        # Separately funded continuations. Keep the full histories, including clearance.
        cut = bank.credit + bank.debit
        for u in ends:
            probe = reserve(bank, [u])
            advance_reserved(probe, [u], reverse=reverse)
            assert probe.settled
            bids[str(u)] = books(probe, cut)
    return {"release": pages, "bids": bids}


def acquire(priority, reverse):
    a = prepare(
        0, placement=1, seed=1879, stock=1, reverse_priority=priority == "reversed"
    )
    assert a.priority[:38].tolist() == DATA[priority]["priority"]
    assert [
        [None if v == a.sink else int(v) for v in a.near[u]] for u in SITES
    ] == CHART
    panel = {}
    for s, v in PAIRS:
        hands = point([next(paths(s, v))])
        panel[f"pair/{s}/{v}"] = [
            exposure(a, (s, v), hands, ((s,),), b, reverse) for b in (0, 1)
        ]
    for tag, triple in CASES.items():
        for name, hands, batches in proposals(triple):
            panel[f"{tag}/{name}"] = [
                exposure(a, triple, hands, batches, b, reverse) for b in (0, 1)
            ]
    return panel


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    tables = {}
    for p in ("ordinary", "reversed"):
        for reverse in (False, True):
            table = acquire(p, reverse)
            if reverse:
                assert tables[p] == table
            else:
                tables[p] = table
            print(
                p,
                "reverse" if reverse else "forward",
                len(table) * 2,
                "openings",
                flush=True,
            )
    raw = json.dumps(tables, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("All release and test books match, including independent traversal reversal.")
