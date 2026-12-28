"""Paid three-door challenges, clearance-by-clearance returns and an outside clock."""

from dataclasses import replace
from pathlib import Path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from price import METER, ENDS, MODES, prepared, physical  # noqa: E402
from run import measure  # noqa: E402

CLOCK = 32670720
TICK1, TICK2, CLOCK_OUT = physical.chart(CLOCK)
LAST_B, B_PILOT = 32674400, 32674407
SELECTIONS = (
    (1, 1, 32670748, 0),
    (1, 1, 32670725, 0),
    (0, 1, 32670748, 0),
    (0, 1, 32670725, 0),
    (0, 1, 32670748, 1),
    (1, 0, 32670748, 0),
)


def archived():
    return json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))


def clean(stage):
    return {
        "grants": list(stage["grants"]),
        "books": {str(u): w for u, w in stage["books"].items()},
    }


def clock_opening(width, priority, cut):
    original, ids, parked, _ = prepared(width, priority, cut)
    group = {CLOCK, TICK1, TICK2, CLOCK_OUT}
    assert not group.intersection(parked) and all(u in ids for u in group)
    hand = original.a.hand.copy()
    for u, v in ((TICK1, CLOCK), (TICK2, CLOCK), (CLOCK, CLOCK_OUT)):
        hand[ids[u]] = physical.chart(u).index(v)
    return physical.Settlement(replace(original.a, hand=hand)).advance(), ids


def first_batch(parent, ids, dose, roster):
    grants = [ids[METER]] * dose
    child = physical.reserve(parent, grants)
    halves = 1 + (int(parent.progress[0]) % 2 != METER % 2)
    physical.advance_reserved(child, grants, limit=halves)
    start = parent.credit + parent.debit
    books = {}
    for i in map(int, np.flatnonzero(child.credit + child.debit != start)):
        u = 2 * child.a.names[i // 2] + i % 2
        sides = physical.chart(u)
        order = tuple(
            2 * child.a.names[k // 2] + int(k) % 2
            for k in child.a.priority[i]
            if k >= 0
        )
        assert set(order) == {v for v in sides if not physical.drain(v // 2)}
        assert roster.setdefault(u, (sides, order)) == (sides, order)
        tape = child.words(i)[int(start[i]) :].tobytes()
        for w in tape:
            if w < 3:
                assert u == METER and child.a.near[i, w] == ids[sides[w]]
        books[str(u)] = tape.hex()
    return dict(grants=[METER] * dose, books=books)


def endpoint_clock(width, priority, reference, roster):
    key = f"{priority}/1/1/32670725/0"
    case = reference["cases"][key]
    initial, ids = clock_opening(width, priority, False)
    hand = initial.a.hand.copy()
    hand[ids[B_PILOT]] = physical.chart(B_PILOT).index(LAST_B)
    bank = physical.Settlement(replace(initial.a, hand=hand)).advance()
    for stage in (
        case["setup"],
        case["shots"]["flight"]["flight"],
        case["shots"]["flight"]["recovery"],
    ):
        bank, replay = measure(bank, ids, stage["grants"], roster)
        assert clean(replay) == stage
    assert bank.debit[ids[B_PILOT]] == bank.credit[ids[B_PILOT]] == 0
    assert bank.stock[ids[B_PILOT]] == bank.stock[ids[METER]] == 1
    out = {}
    for tick in (0, 1):
        after, wait = measure(bank, ids, [B_PILOT] * tick, roster)
        assert after.credit[ids[METER]] == bank.credit[ids[METER]]
        assert after.debit[ids[METER]] == bank.debit[ids[METER]]
        out[str(tick)] = dict(
            wait=clean(wait),
            batches=[first_batch(after, ids, d, roster) for d in range(5)],
        )
    return out


def record(width, reference):
    out = {}
    rosters = [{}, {}]
    for priority in (0, 1):
        roster = rosters[priority]
        for x, mode, fill, cut in SELECTIONS:
            key = f"{priority}/{x}/{mode}/{fill}/{cut}"
            case = reference["cases"][key]
            cold, ids = clock_opening(width, priority, cut)

            def admit(bank, grants):
                bank, stage = measure(bank, ids, grants, roster)
                return bank, clean(stage)

            ready, setup = admit(cold, case["setup"]["grants"])
            assert setup == case["setup"]
            menu = ["flight", "blank"]
            if (x, mode, fill, cut) == SELECTIONS[0]:
                menu += ["directA", "directB", "directAB"]
            for stimulus in menu:
                shot = case["shots"][stimulus]
                captured, flight = admit(ready, MODES[stimulus])
                recovered, recovery = admit(captured, list(ENDS))
                assert flight == shot["flight"] and recovery == shot["recovery"]
                assert not any(
                    recovered.credit[ids[u]] or recovered.debit[ids[u]]
                    for u in (CLOCK, TICK1, TICK2, CLOCK_OUT)
                )
                waited = recovered
                ticks = []
                waits = {}
                for n in (0, 1, 2):
                    if n:
                        source = (TICK1, TICK2)[n - 1]
                        waited, step = admit(waited, [source, source])
                        ticks.append(step)
                    assert waited.credit[ids[CLOCK]] == n
                    batches = [first_batch(waited, ids, d, roster) for d in range(5)]
                    bank = waited
                    serial = []
                    for _ in range(4):
                        bank, step = admit(bank, [METER])
                        serial.append(step)
                        if bank.debit[ids[METER]] - waited.debit[ids[METER]] >= 3:
                            break
                    assert bank.debit[ids[METER]] - waited.debit[ids[METER]] >= 3
                    waits[str(n)] = dict(batches=batches, serial=serial)
                out[key + "/" + stimulus] = dict(ticks=ticks, waits=waits)
    endpoints = [endpoint_clock(width, p, reference, rosters[p]) for p in (0, 1)]
    return dict(
        cases=out,
        rosters=rosters,
        endpoint_clock=endpoints,
        endpoint_pilot=B_PILOT,
        meter=METER,
        doors=physical.chart(METER),
        clock=CLOCK,
        clock_payers=[TICK1, TICK2],
        clock_out=CLOCK_OUT,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run acquisition with assertions enabled")
    ref = archived()
    first = record(5, ref)
    assert first == record(8, ref)
    payload = json.dumps(first, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if "--record" in sys.argv:
        target.write_bytes(gzip.compress(payload, mtime=0))
    else:
        assert gzip.decompress(target.read_bytes()) == payload
    print(
        f"Matched {len(first['cases'])} recovered banks at three clock cuts, five batch doses and one serial assay, on two collars."
    )
