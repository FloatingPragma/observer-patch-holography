"""Native receipt-triggered replies from the two source sites with one common pin setting."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WAKE = run_path(str(HERE.parent / "acquire.py"))
READ = run_path(str(HERE.parent / "read.py"))


def acquire(width):
    rig = WAKE["LAB"]["RIG"]["prepare"](width)
    from engine import Settlement

    loc = rig["loc"]
    a, b, c = rig["homes"]
    bench, depth = READ["inputs"]()
    loaded = {h for h, v in bench.items() if v[0]} | {a}
    donors = []
    for h in depth:
        route = READ["predict"](bench, loaded.copy(), {}, h)
        if (
            route
            and route[-1][1] in (b, c)
            and all(depth.get(v, 6) < 6 for _, v in route)
            and depth[h] < 6
        ):
            donors.append(h)
    assert len(donors) == 8
    base, paid = rig["source_bank"]([a])
    assert not paid and not base.credit.any() and not base.debit.any()
    hands = base.hand.copy()
    for h in (b, c):
        hands[loc(h)] = (int(hands[loc(h)]) + 1) % 3
    turned = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hands, mask=base.mask.copy())
    ).advance()
    roster, collectors = {}, set()
    run = WAKE["LAB"]["instrument"](rig, roster, collectors)
    ext = (124, next(h for h in rig["groups"][6] if str(h).endswith("364114")))
    rows = {}
    for donor in donors:
        arms = {}
        for mounting, opening in (("original", base), ("turned", turned)):
            formed, first = run(opening, donor, 1, {})
            ready = [
                h
                for h in (b, c)
                if any(
                    3 <= z % 8 < 6
                    for z in bytes.fromhex(first["words"].get(str(h), ""))
                )
            ]
            assert len(ready) == 1
            home = ready[0]
            codes = {b: 2, c: 4}
            other = next(h for h in (b, c) if h != home)
            end, reply = run(formed, home, 1, {})
            _, tagged = run(formed, home, 1, {home: codes[home]})
            _, swapped = run(formed, home, 1, {home: codes[other]})
            _, wrong = run(formed, other, 1, {other: codes[other]})
            _, idle = run(formed, home, 0, {})
            probed, third = run(end, 115, 1, {})
            _, off = run(formed, 115, 1, {})
            arms[mounting] = dict(
                formation=first,
                reply=reply,
                tagged=tagged,
                swapped=swapped,
                wrong=wrong,
                idle=idle,
                probe=third,
                off=off,
                prices={
                    k: WAKE["prices"](rig, roster, bank, (a, b, c, *ext))
                    for k, bank in (
                        ("formed", formed),
                        ("replied", end),
                        ("probed", probed),
                    )
                },
                clocks={
                    k: {h: int(bank.credit[loc(h)]) for h in (a, b, c, 115, *ext)}
                    for k, bank in (
                        ("formed", formed),
                        ("replied", end),
                        ("probed", probed),
                    )
                },
            )
        rows[donor] = arms
    _, no_trigger = run(turned, a, 0, {})
    return dict(
        homes=[a, b, c],
        witnesses=ext,
        rows=rows,
        roster=roster,
        collectors=sorted(collectors),
        no_trigger=no_trigger,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = acquire(14)
    assert data == acquire(18)
    encoded = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        tmp = path.with_suffix(".tmp")
        tmp.write_bytes(gzip.compress(encoded, mtime=0))
        tmp.replace(path)
    assert gzip.decompress(path.read_bytes()) == encoded
    print(
        "Eight donors, simultaneous detector mounting, both collars and all controls agree."
    )
