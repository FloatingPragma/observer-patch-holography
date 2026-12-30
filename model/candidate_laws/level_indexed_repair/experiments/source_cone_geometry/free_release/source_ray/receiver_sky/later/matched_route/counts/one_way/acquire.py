"""Run an independently funded transmitter on C's receipt clock and a passive E."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parents[1] / "acquire.py"))
M, SOURCE = RIG["M"], RIG["SOURCE"]
STARTS = tuple(range(3, 304, 15))
END = 313
MOTOR_TURNS = END + 3
CHANGES = {
    "filled-middle": {2: (0, 1), 107: (1, -1), 212: (-1, 1)},
    "vacant-middle": {2: (1, 0), 107: (-1, 1), 212: (1, -1)},
    "parked": {2: (0, 1)},
}


def capture(width):
    import numpy as np
    from continuation import advance_reserved, reserve

    reference = RIG["P"]["GATES"][str(width)]
    b, c = reference["sources"]
    bid = reference["trials"]["blank"]["opening_bids"][1][-1]
    _, e = M["flight"](c, bid, reference["roster"])
    arms = iter(RIG["P"]["ARMS"])

    def expose(opening, pairs, loc, register, words, clock, bids):
        if next(arms) != "blank":
            return {}

        def driver(h, other):
            return min(
                v
                for v in register(h)["doors"]
                if v not in (None, b, other)
                and not {None, b, other}.intersection(register(v)["doors"])
            )

        dc, de = driver(c, e), driver(e, c)
        taps = set(register(de)["doors"]) | set(register(dc)["doors"])
        zone = {c, e}
        for _ in range(4):
            zone |= {v for h in zone for v in register(h)["doors"] if v is not None}
        sham = min(
            h for h in zone - taps - {b, c, e, de, dc} if opening.stock[loc(h)] == 0
        )
        extra = [] if opening.stock[loc(e)] else [loc(e)]
        quiet = reserve(opening, extra)
        advance_reserved(quiet, extra)
        assert quiet.settled and not words(opening, quiet)
        initial = bids(quiet)
        specs = {name: (switches, False, True) for name, switches in CHANGES.items()}
        specs["pause-E"] = (CHANGES["filled-middle"], True, True)
        specs["silent"] = (CHANGES["filled-middle"], False, False)
        rows = {}
        for name, (switches, pause, transmit) in specs.items():
            motors = {
                loc(h): 3 * MOTOR_TURNS + 1 - int(quiet.stock[loc(h)]) for h in (de, dc)
            }
            budget = Counter(motors)
            budget[loc(c)] += (4 * len(STARTS) if transmit else 0) + sum(
                max(ds, 0) for ds, _ in switches.values()
            )
            budget[loc(sham)] += sum(max(dp, 0) for _, dp in switches.values())
            bank = reserve(quiet, budget)
            refill = 3 * (MOTOR_TURNS - 102) if pause else 0
            first = dict(motors)
            first[loc(de)] -= refill
            advance_reserved(bank, first, limit=0)
            marks = {c: 0, e: 0}
            retired, science, shots, toggles, refills = [], [], [], [], []
            pending = None

            def withdraw(h):
                k = loc(h)
                assert bank.stock[k] >= 1
                bank.stock[k] -= 1
                bank.stock[bank.a.sink] += 1

            def address(slot):
                return 2 * bank.a.names[slot // 2] + slot % 2

            def version(h):
                return sum(clock(bank, h))

            while marks[c] < END:
                before = bank.credit + bank.debit
                bank.advance(limit=1)
                issues, receipts = [], {}
                for slot in np.flatnonzero(before != bank.credit + bank.debit):
                    k = int(slot)
                    if k == bank.a.sink:
                        continue
                    h = address(k)
                    for j, raw in enumerate(
                        bank.words(k)[before[k] :], int(before[k]) + 1
                    ):
                        op = int(raw) % 8
                        if op < 3:
                            issues.append((h, register(h)["doors"][op], j))
                        else:
                            receipts[register(h)["incoming"][op - 3], h] = j

                newmarks = set()
                paid = []
                for p, q, i in issues:
                    ticket = [p, q, i, receipts[p, q]]
                    if p in (dc, de):
                        retired.append(["clock", *ticket])
                        if (p, q) in ((dc, c), (de, e)):
                            marks[q] += 1
                            newmarks.add(q)
                    else:
                        assert p == c and pending is not None
                        paid.append(q)
                        if q == e:
                            science.append(ticket)
                        else:
                            retired.append(["other-door", *ticket])
                    withdraw(q)

                if paid:
                    assert paid[0] == e and len(paid) == 3
                    assert set(paid) == set(register(c)["doors"])
                    withdraw(c)
                    assert bank.stock[loc(c)] == pending["resident"]
                    assert bids(bank) == pending["bids"]
                    shots.append(pending)
                    pending = None
                    if pause and len(science) == 8:
                        assert bank.stock[loc(de)] == 1
                        refills.append([science[-1][-1], version(de), refill])
                        advance_reserved(bank, {loc(de): refill}, limit=0)
                if c not in newmarks:
                    continue
                k = marks[c]
                if k in switches:
                    assert pending is None
                    dC, dP = switches[k]
                    versions = [version(c), version(e)]
                    old = bids(bank)
                    for h, delta in ((c, dC), (sham, dP)):
                        if delta == 1:
                            assert bank.stock[loc(h)] == 0
                            advance_reserved(bank, {loc(h): 1}, limit=0)
                        elif delta == -1:
                            assert bank.stock[loc(h)] == 1
                            withdraw(h)
                    assert versions == [version(c), version(e)]
                    toggles.append([k, dC, dP, versions, old, bids(bank)])
                if transmit and k in STARTS:
                    assert pending is None
                    bank.mask[loc(c)] |= 16
                    pending = dict(
                        trigger=version(c),
                        resident=int(bank.stock[loc(c)]),
                        bids=bids(bank),
                    )
                    advance_reserved(bank, {loc(c): 4}, limit=0)
            assert pending is None and len(shots) == (len(STARTS) if transmit else 0)
            fresh = words(quiet, bank)
            rows[name] = dict(
                homes=[b, c, e, de, dc, sham],
                original_bids=initial,
                final_bids=bids(bank),
                switches=toggles,
                shots=shots,
                refills=refills,
                science=science,
                retired=retired,
                words=fresh,
                prior={h: bytes(quiet.words(loc(int(h)))).hex() for h in fresh},
            )
        return rows

    return SOURCE["MOUNT"](width, continuation=expose, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    raw = json.dumps(
        {str(w): capture(w) for w in (14, 18)}, sort_keys=True, separators=(",", ":")
    ).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Both native collars reproduce all one-way measurements.")
