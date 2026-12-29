"""Select a later target reply, or admit a witnessed acknowledgement before it."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
PROBE = run_path(str(HERE.parent / "read.py"))
LAB, RADAR, CARRIER, work = (PARENT[k] for k in ("LAB", "RADAR", "CARRIER", "WORK"))
OLD = PROBE["load"](HERE.parent / "books.json.gz")


def capture(width):
    rig = LAB["RIG"]["prepare"](width)
    from continuation import reserve, advance_reserved
    from engine import Settlement

    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    doors = base.hand.copy()
    for h, n in ((b, 1), (c, 1), (30, 2)):
        doors[loc(h)] = (int(doors[loc(h)]) + n) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=doors, mask=base.mask.copy())
    ).advance()
    witness = CARRIER["rows"]["B3"]
    donor = witness["donor"]
    bag = [loc(donor)] * 3
    armed = reserve(base, bag)
    armed.mask[loc(donor)] = 1
    for h in (b, c):
        armed.mask[loc(h)] = 2
    for h in CARRIER["guards"]:
        armed.mask[loc(h)] |= 4
    advance_reserved(armed, bag)
    job = reserve(armed, [loc(23)])
    advance_reserved(job, [loc(23)], limit=0)
    members = (27, 20, 23, 16, 18, b, c)
    chart = {}

    def tape(a, z):
        records = RADAR["PRIORITY"]["FRESH"](a, z, mesh)
        for h in records:
            if h not in chart:
                chart[h] = RADAR["ROSTER"](mesh, int(h))
        return {h: w.hex() for h, w in records.items()}

    def meters(q):
        return {h: [int(q.credit[loc(h)]), int(q.debit[loc(h)])] for h in members}

    def outward(cut, policy="original"):
        early_funds = [loc(20)] * 3 if policy != "original" else []
        q = reserve(cut, [loc(27)] * 6 + early_funds)
        advance_reserved(q, [loc(27)] * 6, limit=0)
        slot = RADAR["ROSTER"](mesh, 20)["incoming"].index(27) + 3
        start = int(cut.credit[loc(20)] + cut.debit[loc(20)])
        receipt = None
        while not q.mask[loc(23)] & 8:
            payers = [
                k for k in np.flatnonzero(q.stock[: mesh.sink] > 1) if k != loc(23)
            ]
            assert payers
            for k in payers:
                assert work(q, int(k)) is not None
                if receipt is None:
                    fresh = q.words(loc(20))[start:]
                    if any(int(op) % 8 == slot for op in fresh):
                        receipt = len(fresh)
                        q.mask[loc(20)] |= 8
                        if early_funds:
                            advance_reserved(q, early_funds, limit=0)
                        if policy == "express":
                            while not q.mask[loc(23)] & 8:
                                assert work(q, loc(20)) is not None
                if q.mask[loc(23)] & 8:
                    break
        assert receipt is not None
        return q, receipt

    def run(q, choice, ack, relay_funded=False):
        funding = [loc(23)] * 6 + [loc(16)] * 3
        if not relay_funded:
            funding.extend([loc(20)] * 3)
        shot = reserve(q, funding)
        advance_reserved(shot, funding, limit=0)
        triggered = False
        acknowledged = False
        direct = 0

        def until(home, goal):
            for _ in range(3):
                ticket = work(shot, loc(home))
                assert ticket is not None
                if ticket[1] == str(goal):
                    return
            raise AssertionError("missing working door")

        while direct < choice:
            h = loc(23)
            peer = int(shot.near[h, int(shot.hand[h])])
            if peer == loc(20) and direct + 1 == choice:
                shot.mask[h] |= 16
            ticket = work(shot, h)
            assert ticket is not None
            if peer == loc(16):
                triggered = True
                if ack == "before" and not acknowledged:
                    until(16, 23)
                    acknowledged = True
            if peer == loc(20):
                direct += 1
        assert ack != "before" or acknowledged
        at_reply = reserve(shot, [])
        until(20, 27)
        assert shot.mask[loc(27)] & 16
        at_return = reserve(shot, [])
        if not acknowledged:
            if not triggered:
                until(23, 16)
            until(16, 23)
        at_ack = reserve(shot, [])
        shot.advance()
        assert shot.settled and not shot.remaining
        parts = [q, at_reply, at_return, at_ack, shot]
        return shot, dict(
            parts=[tape(x, y) for x, y in zip(parts, parts[1:])],
            meters=[meters(s) for s in parts[:4]],
        )

    rows = {}
    for index in (0, 1, 2):
        if index in (0, 2):
            q, coupon = outward(job)
            pulse = tape(job, q)
            prior = OLD["rows"]["B3/0/23"][index]["shots"]["27/6/2/0/parked/coupon"]
            assert coupon == prior["coupon"] and all(
                prior["words"][h].startswith(w) for h, w in pulse.items()
            )
            target = q.words(loc(23))[int(job.credit[loc(23)] + job.debit[loc(23)]) :]
            assert all(int(op) % 8 >= 3 for op in target)
            arms = {}
            last = None
            for n in (1, 2):
                for ack in ("after", "before"):
                    if index == 0 and n == 1 and ack == "before":
                        continue
                    final, r = run(q, n, ack)
                    if last is not None:
                        for field in ("stock", "hand", "credit", "debit", "sent"):
                            assert np.array_equal(
                                getattr(last, field), getattr(final, field)
                            )
                    last = final
                    arms[f"{n}/{ack}"] = r
            gates = {}
            for policy in ("funded", "express"):
                q2, token = outward(job, policy)
                final, series = run(q2, 1, "after", relay_funded=True)
                for field in ("stock", "hand", "credit", "debit", "sent"):
                    assert np.array_equal(getattr(final, field), getattr(last, field))
                gates[policy] = dict(prefix=tape(job, q2), coupon=token, shot=series)
            rows[index] = dict(
                opening=meters(job), prefix=pulse, coupon=coupon, arms=arms, relay=gates
            )
        if index < 2:
            count = int(job.debit.sum())
            while int(job.debit.sum()) == count:
                job.advance(limit=1)
    return dict(rows=rows, sources=[b, c], roster=chart)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = capture(14)
    assert data == capture(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both collars reproduce the registered outbound query and seven target programmes and four relay controls."
    )
