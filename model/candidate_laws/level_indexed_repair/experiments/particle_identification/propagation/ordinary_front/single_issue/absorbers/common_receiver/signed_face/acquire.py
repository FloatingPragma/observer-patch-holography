"""Measure signed arrival, local work and source substitution at the common receiver."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "pilot.py"))
A, BASE = LAB["A"], LAB["BASE"]
C, J, S, F = LAB["C"], LAB["J"], LAB["S"], LAB["F"]
FACE = (C, 238, 235, 250, 255, 248)
REVIEWERS = ((212, 235), (252, 255))
KINDS = ("via390", "via1640", "local", "vacant", "unmarked")


DETOURS = {
    1: (250, 255, 252, 243, 246, 245, 202, 219, 212, 215, 208, 233, 238, 237),
    -1: (250, 235, 212, 219, 202, 245, 246, 243, 252, 229, 230, 227, 248, 237),
}


def acquire(detour=False):
    op = BASE["prepare"](202)
    ids = {2 * h + k: 2 * j + k for j, h in enumerate(op.names) for k in (0, 1)}
    names = {i: int(u) for u, i in ids.items() if op.active[i]}

    def name(i):
        return names.get(int(i))

    chart = {
        u: ([name(v) for v in op.near[ids[u]]], [name(v) for v in op.priority[ids[u]]])
        for u in set((*FACE, J, 212, 252)).union(
            name(v)
            for station in FACE
            for v in op.near[ids[station]]
            if name(v) is not None
        )
    }
    if detour:
        for u in set().union(*DETOURS.values()):
            chart[u] = (
                [name(v) for v in op.near[ids[u]]],
                [name(v) for v in op.priority[ids[u]]],
            )
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    paths = old["paths"]
    assert set(FACE).intersection(set().union(*paths)) == {C}

    def admit(bank, donors):
        nodes = [ids[u] for u in donors]
        trial = A["reserve"](bank, nodes)
        A["advance_reserved"](trial, nodes, limit=0)
        return trial

    def run(bank, until=None):
        events = []
        while not bank.settled:
            cr, dr = bank.credit.copy(), bank.debit.copy()
            bank.advance(limit=1)
            send = np.flatnonzero(bank.debit != dr).tolist()
            recv = np.flatnonzero(bank.credit != cr).tolist()
            assert len(send) == len(recv) <= 1
            if send:
                i, j = send[0], recv[0]
                events.append(
                    [name(i), name(j), int(bank.words(i)[-1]), int(bank.words(j)[-1])]
                )
                if name(j) == until:
                    break
        return events

    def face_read(bank):
        test = admit(bank, [u for u in FACE for _ in range(2)])
        ring = [BASE["pay"](test, ids[u]) for u in FACE]
        assert all(ring)
        return ring

    design, rows = {}, {}
    kinds = ("via1640", "local", "vacant") if detour else KINDS
    outlets = (J,) if detour else (J, 238)
    for kind, mid_direction, outlet in product(kinds, (-1, 1), outlets):
        # The occupied face inlets are disjoint from the preparation routes.
        selected = paths[int(kind == "via1640")]
        stock = op.active.astype(np.int32)
        stock[ids[C]] = 0
        for u in A["WATCH"]:
            stock[ids[u]] = 0
        marks = np.zeros_like(op.mask)
        if kind != "unmarked":
            marks[ids[J if kind == "local" else S]] = 1
        hand = op.hand.copy()

        def point(u, v):
            hand[ids[u]] = list(op.near[ids[u]]).index(ids[v])

        for path in paths:
            for src, dst in zip(path, path[1:]):
                point(src, dst)
        point(F, selected[2])
        for side in (-1, 1):
            for k in (1, 2):
                point(FACE[side * k], FACE[side * (k - 1)])
        point(FACE[3], FACE[mid_direction * 2])
        for pilot, reporter in REVIEWERS:
            point(pilot, reporter)
        if detour:
            path = DETOURS[mid_direction]
            assert set(path[:-1]).isdisjoint(paths[1])
            for src, dst in zip(path, path[1:]):
                point(src, dst)
            # Fix the unused face doors so the initial absolute paid sum is zero.
            if mid_direction == 1:
                point(235, 212)
                point(248, 237)
            else:
                point(238, 235)
                point(255, 252)
        point(C, outlet)
        initial = BASE["Settlement"](
            replace(op, stock=stock, hand=hand, mask=marks)
        ).advance()
        assert initial.settled and not (initial.credit + initial.debit).any()
        donor = [] if kind == "vacant" else [J if kind == "local" else S]
        bank = admit(initial, donor)
        prefix = run(bank)
        expected = (
            []
            if kind == "vacant"
            else (
                [[J, C, 8 + chart[J][0].index(C), 11 + chart[C][1].index(J)]]
                if kind == "local"
                else old["results"][f"{selected[2]}/1/1/{int(kind != 'unmarked')}"][
                    "events"
                ]
            )
        )
        assert prefix == expected
        label = f"{kind}/{mid_direction}/{outlet}"
        design[label] = {"prefix": prefix, "before": face_read(bank)}
        for depth in (13,) if detour else range(4):
            # mid_direction=+ uses 238 as final relay. The six combinations
            # use the same two mountings for all three magnitudes.
            donor = [250] if detour else [FACE[mid_direction * depth]] if depth else []
            trial = admit(bank, donor)
            incoming = run(trial, until=C)
            assert len(incoming) == depth and (not depth or incoming[-1][1] == C)
            word = trial.words(ids[C]).tobytes().hex()
            bids = []
            for n in range(3):
                measured = admit(trial, [C] * n)
                bids.append(BASE["pay"](measured, ids[C]))
            if detour:
                rows[f"{label}/{depth}"] = {
                    "stimulus": incoming,
                    "book": word,
                    "after": face_read(trial),
                    "bids": bids,
                }
                continue
            check = admit(trial, [u for u, _ in REVIEWERS])
            pilot_tickets = [BASE["pay"](check, ids[u]) for u, _ in REVIEWERS]
            assert all(pilot_tickets)
            review = {v: check.words(ids[v]).tobytes().hex() for _, v in REVIEWERS}
            rows[f"{label}/{depth}"] = {
                "stimulus": incoming,
                "book": word,
                "after": face_read(trial),
                "bids": bids,
                "reports": review,
                "closing": pilot_tickets,
            }
    return {"chart": chart, "mounts": design, "rows": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    for detour, filename in ((False, "books.json.gz"), (True, "detours.json.gz")):
        raw = json.dumps(
            acquire(detour), sort_keys=True, separators=(",", ":")
        ).encode()
        archive = HERE / filename
        if sys.argv[1:] and not archive.exists():
            with archive.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(archive.read_bytes())
    print("80 signed pulse preparations and six equal-circulation detours reproduced.")
