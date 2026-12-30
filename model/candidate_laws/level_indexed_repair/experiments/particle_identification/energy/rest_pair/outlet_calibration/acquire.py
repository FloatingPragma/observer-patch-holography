"""Couple actual restored OW-02 captures to a fixed set of paid doors and outlets."""

import gzip
import json
import sys
from dataclasses import replace
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
REST = run_path(str(HERE.parent / "acquire.py"))
METER = run_path(str(HERE.parent / "optical_x/mobile_meter/acquire.py"))
P, A, B = (REST[k] for k in ("P", "A", "B"))
CREW = (
    32670725,
    32670726,
    32674307,
    32674310,
    32674328,
    32674330,
    32674335,
    32676864,
    32676866,
    32676868,
    32676871,
    32676893,
    32676894,
)
OUT = tuple(sorted({v for u in CREW for v in P.chart(u)} - set(CREW)))
ACTIVE = (*CREW, *OUT)


def copy(bank, ids):
    return METER["Lab"](METER["clone"](bank, ids, space=18000, roster=ACTIVE), ids)


def current(lab):
    return lab.b.credit + lab.b.debit


def settle(lab, reverse):
    # Each open worker may spend its surplus only. Exterior recipients sign
    # all payments and hold them for the collector throughout the batch.
    base = current(lab)
    while True:
        active = [(lab.ids[u], int(lab.b.stock[lab.ids[u]]) - 1) for u in CREW]
        if reverse:
            active.reverse()
        jobs = [i for i, count in active for _ in range(count)]
        if not jobs:
            break
        lab.command(jobs)
    assert all(lab.b.stock[lab.ids[u]] == 1 for u in CREW)
    for u in OUT:
        i = lab.ids[u]
        n = int(lab.b.credit[i] + lab.b.debit[i] - base[i])
        assert lab.b.stock[i] >= n and (lab.b.words(i)[base[i] :] >= 3).all()
        lab.b.stock[i] -= n
        lab.b.stock[lab.b.a.sink] += n
    return lab.pages(base)


def survey(lab):
    # Each sale is on its own copy. Signed issue and receipt reveal the
    # previously ready door without pre-turning any other inquiry.
    shots = []
    for u in CREW:
        spare = copy(lab.b, lab.ids)
        i = spare.ids[u]
        n = 2
        spare.funds(u, n)
        spare.command([i])
        shots.append([n, *spare.ticket(u)[:4]])
    return shots


def restored(base, ids, kind, arm):
    hand = base.a.hand.copy()
    for letter, path in zip("AB", (REST["F"], REST["G"]), strict=True):
        if kind == "local" or letter not in arm:
            for u in path[:-1]:
                hand[ids[u]] = (hand[ids[u]] + 1) % 3
    origin = P.Settlement(replace(base.a, hand=hand)).advance()
    funding = [
        ids[(REST["ARRIVAL"] if kind == "flight" else dict(A=A, B=B))[c]] for c in arm
    ]
    bank = P.reserve(origin, funding)
    P.advance_reserved(bank, funding)
    assert bank.settled
    lab = copy(bank, ids)
    return lab, lab.pages(origin.credit + origin.debit)


def capture(width, priority, reverse):
    base, ids = REST["opening"](width, priority, "normal", True)
    blank, _ = restored(base, ids, "flight", "")
    fill = [u for u in CREW if blank.b.stock[ids[u]] == 0]
    assert A in fill and B in fill
    roster = {
        str(u): [
            list(P.chart(u)),
            [blank.names[int(j)] for j in blank.b.a.priority[ids[u]] if j >= 0],
        ]
        for u in ACTIVE
    }
    singles = {}
    for mode in ("flight", "local"):
        for arm in ("", "A", "B", "AB"):
            lab, inbound = restored(base, ids, mode, arm)
            assert np.array_equal(lab.b.hand, blank.b.hand)
            initial = survey(lab)
            for u in fill:
                lab.funds(u, 1)
            bills = settle(lab, reverse)
            singles[f"{mode}/{arm}"] = dict(
                inbound=inbound, initial=initial, observations=bills, final=survey(lab)
            )
    for u in fill:
        blank.funds(u, 1)
    for u in CREW:
        blank.funds(u, 3)
    warm = settle(blank, reverse)
    initial = survey(blank)
    period = {}
    for letter, site in (("A", A), ("B", B)):
        lab = copy(blank.b, ids)
        lab.funds(site, 4032)
        bills = settle(lab, reverse)
        period[letter] = dict(observations=bills, final=survey(lab))
    return dict(
        roster=roster,
        fill=fill,
        singles=singles,
        warm=warm,
        warm_survey=initial,
        period=period,
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a new archive.")
    runs = {}
    for priority in (False, True):
        for reverse in (False, True):
            row = capture(3, priority, reverse)
            assert capture(5, priority, reverse) == row
            runs[f"{int(priority)}/{int(reverse)}"] = row
    raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All eight priority, service order and collar combinations reproduce.")


if __name__ == "__main__":
    main()
