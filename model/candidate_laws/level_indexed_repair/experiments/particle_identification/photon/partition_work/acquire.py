"""Acquire science, commissioning and work-challenge receipts at a Level 202 three-port station."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
cal = runpy.run_path(str(HERE.parents[1] / "joint/weak_weights/late_choice/acquire.py"))
old = cal["old"]
sphere, mounted, counts, delta = (
    cal[k] for k in ("sphere", "mounted", "counts", "delta")
)
J, G, PILOT = cal["W"], cal["G"], cal["A"]
OUTPUTS = sphere.chart(J)


def geometry(width):
    core = {J, *OUTPUTS}
    cover = core.copy()
    for _ in range(width):
        cover |= {v for u in cover for v in sphere.chart(u)}
    mesh = sphere.native_map(cover)
    ids = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)
    }
    roster = {}
    for u in core | {v for u in core for v in sphere.chart(u)}:
        sides = sphere.chart(u)
        assert all(
            not sphere.drain(v // 2) and mesh.near[ids[u], k] == ids[v]
            for k, v in enumerate(sides)
        )
        slots = [next(v for v in sides if ids[v] == i) for i in mesh.priority[ids[u]]]
        roster[str(u)] = [sides, slots]
    stock = np.zeros_like(mesh.stock)
    for u in core:
        stock[ids[u]] = 1
    return replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask)), ids, roster


def issue(bank, i, n):
    before = counts(bank)
    for _ in range(n):
        assert int(mounted(bank, [i])) == 0
    return delta(bank, before)


def capacities(bank, ids):
    result = []
    for u in OUTPUTS:
        fork = sphere.reserve(bank, [])
        before = counts(fork)
        paid = 0
        while (status := mounted(fork, [ids[u]])) == 0:
            paid += 1
            assert paid <= 30
        assert int(status) == 8
        result.append(delta(fork, before))
    return result


def trial(mesh, ids, first, targets, slow=False, extra=False):
    hand = mesh.hand.copy()
    hand[ids[J]] = first
    cold = sphere.Settlement(replace(mesh, hand=hand)).advance()
    reserve = {ids[J]: 12, ids[G]: 18, ids[PILOT]: 18}
    for u in OUTPUTS:
        reserve[ids[u]] = reserve.get(ids[u], 0) + 1
    bank = sphere.reserve(cold, reserve)
    slots = []
    next_side = first
    for number, wanted in enumerate(targets, start=1):
        pilot, reply = {}, {}
        if slow:
            sphere.advance_reserved(bank, [ids[PILOT]] * 3, limit=0)
            pilot = issue(bank, ids[PILOT], 3)
            reply = issue(bank, ids[J], 1)
            next_side = (next_side + 1) % 3
        turns = (wanted - next_side) % 3
        sphere.advance_reserved(bank, [ids[J]] * turns, limit=0)
        steering = issue(bank, ids[J], turns)
        sphere.advance_reserved(bank, [ids[G]] * 3, limit=0)
        drive = issue(bank, ids[G], 3)
        accepted = int(bank.credit[ids[J]])
        signal = issue(bank, ids[J], 1)
        deposit = int(extra and number == 2)
        if deposit:
            sphere.advance_reserved(bank, [ids[OUTPUTS[wanted]]], limit=0)
        slots.append(
            dict(
                pilot=pilot,
                reply=reply,
                steer=steering,
                drive=drive,
                credit=accepted,
                signal=signal,
                extra=deposit,
                capacity=capacities(bank, ids),
            )
        )
        next_side = (wanted + 1) % 3
    return slots


def run(width):
    mesh, ids, roster = geometry(width)
    trials = {}
    for first in range(3):
        schedule = [(first + i) % 3 for i in range(6)]
        trials[f"passive/{first}"] = trial(mesh, ids, first, schedule)
    for a, b, c in product(range(3), repeat=3):
        schedule = [a, b, c, (a + b) % 3, (a + c) % 3, (b + c) % 3]
        for setting, slow, extra in (
            ("balanced", False, False),
            ("slow", True, False),
            ("added", False, True),
        ):
            trials[f"{setting}/{a}{b}{c}"] = trial(mesh, ids, 0, schedule, slow, extra)
    standards = []
    cold = sphere.Settlement(mesh).advance()
    for u in OUTPUTS:
        for n in (0, 1, 2, 6):
            g = [ids[u]] * n
            bank = sphere.reserve(cold, g)
            sphere.advance_reserved(bank, g, limit=0)
            standards.append([u, n, capacities(bank, ids)])
    return dict(
        junction=J,
        donor=G,
        pilot=PILOT,
        outputs=OUTPUTS,
        roster=roster,
        standards=standards,
        trials=trials,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = run(3)
    assert data == run(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(target.read_bytes())
    print(
        "84 six-slot runs plus 12 calibration runs agree on the two physical collars."
    )
