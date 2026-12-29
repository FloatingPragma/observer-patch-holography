"""Send a new seal from a fixed source-side station and turn a second seal at the enrolled receiver."""

import gzip
import json
import sys
from dataclasses import replace
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
RR = run_path(str(HERE.parent / "acquire.py"))
RADAR, LAB, CARRIER = RR["RADAR"], RR["LAB"], RR["CARRIER"]
WORK = run_path(str(HERE.parents[1] / "carrier/acquire.py"))["pay"]


def capture(width):
    rig = LAB["RIG"]["prepare"](width)
    from continuation import reserve, advance_reserved
    from engine import Settlement

    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, n in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + n) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    chart = {}

    def tape(start, end):
        words = RADAR["PRIORITY"]["FRESH"](start, end, mesh)
        for h in words:
            if h not in chart:
                chart[h] = RADAR["ROSTER"](mesh, int(h))
        return {h: ops.hex() for h, ops in words.items()}

    def give(parent, h, n, limit=-1):
        bag = [loc(h)] * n
        q = reserve(parent, bag)
        advance_reserved(q, bag, limit=limit)
        return q

    def quote(cut, h):
        offers = []
        for n in (0, 1, 2):
            fork = give(cut, h, n, limit=0)
            invoice = WORK(fork, loc(h))
            offers.append(tape(cut, fork))
            if invoice is not None:
                return offers
            assert not offers[-1]
        raise AssertionError("missing bidder")

    def shot(cut, anchor, target, n, amount, delay, gate=None, coupon=False):
        ia, it = loc(anchor), loc(target)
        fund = [ia] * n
        turn = [it] * amount
        q = reserve(cut, fund + turn)
        assert not np.any(q.mask & 24)
        at_relay = None
        relay = loc(20)
        incoming = RADAR["ROSTER"](mesh, 20)["incoming"].index(27) + 3

        def register():
            nonlocal at_relay
            if coupon and at_relay is None:
                start = int(cut.credit[relay] + cut.debit[relay])
                extension = q.words(relay)[start:]
                if any(int(op) % 8 == incoming for op in extension):
                    at_relay = len(extension)
                    q.mask[relay] |= 8

        if not coupon:
            q.mask[ia] |= 8
        advance_reserved(q, fund, limit=0)
        if gate is not None:
            # A mounted queue buys ordinary single issues in the same index order
            # on both copies. Only the parked copy withholds the target permission.
            assert anchor == 27 and amount == 2 and delay == 0
            while not q.mask[it] & 8:
                active = [
                    int(k)
                    for k in np.flatnonzero(q.stock[: mesh.sink] > 1)
                    if gate == "released" or k != it
                ]
                if not active:
                    break
                for payer in active:
                    assert WORK(q, payer) is not None
                    register()
                    if q.mask[it] & 8:
                        break
            if not q.mask[it] & 8:
                raise AssertionError(
                    "outgoing registered beam failed before the gate opened"
                )
        heard = armed = None
        while True:
            register()
            if heard is None and q.mask[it] & 8:
                heard = int(q.credit[it])
            if (
                heard is not None
                and armed is None
                and int(q.credit[it]) >= heard + delay
            ):
                armed = [int(q.credit[it]), int(q.debit[it])]
                q.mask[it] |= 16
                advance_reserved(q, turn, limit=0)
            if q.mask[ia] & 16 or q.settled:
                break
            q.advance(limit=1)
        at_return = {str(h): int(q.credit[loc(h)]) for h in (anchor, target, b, c)}
        opening = {
            str(h): [int(cut.credit[loc(h)]), int(cut.debit[loc(h)])]
            for h in (anchor, target, b, c)
        }
        return {
            "coupon": at_relay,
            "words": tape(cut, q),
            "opening": opening,
            "heard": heard,
            "armed": armed,
            "last": at_return,
            "returned": bool(q.mask[ia] & 16),
        }

    rows = {}
    for arm in ("B3", "C3", "blank"):
        old = CARRIER["rows"][arm]
        donor = old["donor"]
        n = 0 if arm == "blank" else 3
        budget = [loc(donor)] * n
        op = reserve(base, budget)
        op.mask[loc(donor)] = 1
        for h in (b, c):
            op.mask[loc(h)] = 2
        for h in CARRIER["guards"]:
            op.mask[loc(h)] |= 4
        advance_reserved(op, budget)
        for guide in (0, 23, 115) if arm == "B3" else (0,):
            prepared = give(op, guide, 1) if guide else op
            for caller in (20, 23):
                move = give(prepared, caller, 1, limit=0)
                oldrow = old["modes"]["route"]
                if guide:
                    oldrow = oldrow["guides"][str(guide)]
                witness = oldrow["arms"][str(caller)]
                cuts = []
                target = caller
                for k in range(3):
                    snapshots = {}
                    for anchor in (27, b):
                        if target == anchor:
                            continue
                        for n, amount, delay in (
                            (2, 2, 0),
                            (6, 0, 0),
                            (6, 2, 0),
                            (6, 6, 0),
                            (6, 6, 1),
                            (12, 6, 0),
                        ):
                            snapshots[f"{anchor}/{n}/{amount}/{delay}"] = shot(
                                move, anchor, target, n, amount, delay
                            )
                    if arm == "B3" and guide == 0:
                        for gate in ("parked", "released"):
                            snapshots[f"27/6/2/0/{gate}"] = shot(
                                move, 27, target, 6, 2, 0, gate
                            )
                    if arm == "B3" and guide in (0, 115):
                        for gate in (
                            (None, "parked", "released") if guide == 0 else (None,)
                        ):
                            key = f"27/6/2/0/{gate or 'ordinary'}/coupon"
                            snapshots[key] = shot(move, 27, target, 6, 2, 0, gate, True)
                    cuts.append(
                        {
                            "target": target,
                            "quote": quote(move, target),
                            "shots": snapshots,
                        }
                    )
                    if k < 2:
                        paid = int(move.debit.sum())
                        old_credit = move.credit.copy()
                        while int(move.debit.sum()) == paid:
                            move.advance(limit=1)
                        (site,) = np.flatnonzero(move.credit != old_credit)
                        target = 2 * mesh.names[int(site) // 2] + int(site) % 2
                move.advance()
                assert {
                    h: bytes(w & ~128 for w in bytes.fromhex(raw)).hex()
                    for h, raw in witness["words"].items()
                } == tape(prepared, move)
                rows[f"{arm}/{guide}/{caller}"] = cuts
    return {"sources": [b, c], "roster": chart, "rows": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = capture(14)
    assert data == capture(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "Matched all fixed-anchor echoes, failed returns and guide controls on both collars."
    )
