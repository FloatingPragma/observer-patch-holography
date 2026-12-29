"""Two independently paid batches and a simultaneous-admission control."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))["WAKE"]
PAID = run_path(str(HERE.parent / "read.py"))
BASE = PAID["BASE"]


def acquire(width):
    from numpy import flatnonzero

    rig = LAB["LAB"]["RIG"]["prepare"](width)
    from continuation import reserve, advance_reserved
    from engine import Settlement

    loc = rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, turn in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + turn) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    roster = {}
    collected = set()
    shot = LAB["LAB"]["instrument"](rig, roster, collected)
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    rows = {}
    for donor in old["donors"]:
        trials = {}
        for k in range(4):
            bank, prefix = shot(base, donor, k, {})
            assert (
                prefix == old["rows"][str(donor)]["budgets"][str(k)]["shots"]["plain"]
            )
            end, plain = shot(bank, 16, 6, {})
            _, tagged = shot(bank, 16, 6, {16: 16})
            trials[k] = dict(
                plain=plain,
                tagged=tagged,
                start={h: int(bank.credit[loc(h)]) for h in (16, 20, 23, 115)},
                before=LAB["prices"](rig, roster, bank, (b, c)),
                after=LAB["prices"](rig, roster, end, (b, c)),
            )
        funding = [loc(donor)] * 3 + [loc(16)] * 6
        both = reserve(base, funding)
        both.mask[loc(16)] |= 16
        advance_reserved(both, funding)
        assert both.settled
        words = {}
        mesh = rig["mesh"]
        for ix in flatnonzero(both.credit + both.debit):
            h = 2 * mesh.names[ix // 2] + int(ix % 2)
            roster[str(h)] = LAB["LAB"]["RIG"]["RIG"]["roster"](mesh, h)
            words[str(h)] = both.words(ix).tobytes().hex()
        rows[donor] = dict(
            trials=trials, joint=words, prices=LAB["prices"](rig, roster, both, (b, c))
        )
        assert both.stock[mesh.sink] == base.stock[mesh.sink]
    return dict(
        homes=[a, b, c],
        donors=old["donors"],
        rows=rows,
        roster=roster,
        collectors=sorted(collected),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--native", action="store_true")
    args = cli.parse_args()
    if not __debug__ or args.record and not args.native:
        raise SystemExit("Use assertions. Recording requires a native replay.")
    dest = HERE / "books.json.gz"
    if args.native:
        data = acquire(14)
        assert data == acquire(18)
        encoded = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        if args.record:
            dest.write_bytes(gzip.compress(encoded, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == encoded
    data = json.loads(gzip.decompress(dest.read_bytes()))
    for donor, row in data["rows"].items():
        for n, r in row["trials"].items():
            print(
                donor[-6:],
                n,
                r["start"],
                r["tagged"]["words"].get("20"),
                r["before"],
                r["after"],
            )
        print("joint", row["joint"].get("20"))
