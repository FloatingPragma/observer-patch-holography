"""Reverse a bought local current at actual optical catches and four standard sites."""

from pathlib import Path
from runpy import run_path
import ctypes
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
MOBILE = (
    HERE.parents[3]
    / "experiments/particle_identification/energy/rest_pair/optical_x/mobile_meter"
)
OLD = run_path(str(MOBILE / "receipt_phase/acquire.py"))
FLIGHT = OLD["FLIGHT"]
G = OLD["G"]
# Near relay and target are reciprocally linked; the distant end is the door
# immediately preceding 'target' in the physical relay cycle.
REL = {
    "P": (OLD["P"], 33363974),
    "Y": (OLD["Y"], 33360903),
    "N": (OLD["N"], 33358343),
    "Z": (33358343, 33358338),
    "T": (OLD["T"], 33363974),
    "C": (33358338, 33358343),
    "L exit": (33363982, 33363981),
    "B exit": (33363999, 33363992),
}


def clone(cut, roster):
    return FLIGHT["Lab"](
        FLIGHT["clone"](cut.b, cut.ids, space=50, roster=roster), cut.ids
    )


def age(lab, u):
    i = lab.ids[u]
    return [int(lab.b.debit[i]), int(lab.b.credit[i])]


def trial(cut, label, mode, guide, sign, *, in_place=False):
    target, relay = REL[label]
    peers = G["PEERS"]
    if in_place:
        assert label in ("P", "Y")
        relay = peers(target)[cut.b.hand[cut.ids[target]]]
    j = peers(relay).index(target)
    far = peers(relay)[j - 1]
    sites = {v for u in (target, relay, far) for v in (u, *peers(u))}
    lab = clone(cut, sites)
    b, ids = lab.b, lab.ids
    # Calibrate on a disposable preparation with one resident at each site.
    # Restore the caught stock to the target only after its receipt was parked.
    caught = OLD["Y"] if label == "Y" else OLD["P"]
    assert b.stock[ids[caught]] == 2 and b.stock[ids[OLD["X"]]] == 0
    cut_start = age(lab, caught)
    if not in_place or mode != "loaded":
        lab.park(caught)
    prep = []
    turns = ((relay, far), (far, relay))
    if not in_place:
        turns = ((target, relay), *turns)
    for u, v in turns:
        if in_place:
            # The original target is shuttered, including against incoming
            # setup traffic. A source turn must not even park a later
            # commissioning receipt at the target.
            i = ids[u]
            k = int(b.hand[i])
            j = peers(u).index(v)
            assert all(peers(u)[(k + n) % 3] != target for n in range((j - k) % 3))
        lab.face(u, v, prep)
    for u in (relay, far):
        assert b.stock[ids[u]] == 1
        lab.park(u)
    if mode == "loaded" and not in_place:
        if label in ("P", "Y"):
            b.stock[b.a.sink] -= 1
        lab.funds(target, 1)
    elif mode == "replacement":
        assert label in ("P", "Y")
        lab.funds(target, 1)
    assert not any(b.mask[ids[u]] for u in (target, relay, far))
    before = b.credit + b.debit
    starts = {u: age(lab, u) for u in sites}
    chart = {
        u: [
            [lab.names.get(int(v)) for v in ports[ids[u]]]
            for ports in (b.near, b.priority)
        ]
        for u in sites
    }
    bids = []

    def offer(u):
        command = np.array([ids[u]], dtype=np.int32)
        status = int(
            lab.engine.mounted(
                ctypes.byref(lab.view),
                b.a.sink,
                b.a.bea,
                b.front.shape[1],
                command.ctypes.data,
                1,
            )
        )
        assert status in (0, 8)
        ticket = lab.ticket(u) if status == 0 else None
        bids.append([u, status, ticket])
        return status

    # Start each source transfer with the same reciprocal doors.
    if sign == "plus":
        lab.funds(relay, 2)
        assert offer(relay) == 0
        assert bids[-1][2][1] == far
    elif sign == "minus":
        lab.funds(far, 2)
        assert offer(far) == 0
        assert bids[-1][2][1] == relay
    else:
        for u in (relay, far):
            lab.funds(u, 1)
    assert b.stock[ids[relay]] == b.stock[ids[far]] == 1
    if guide in ("bypass", "bypass parked"):
        # Advance the relay one door after the signed current without
        # changing its stock or that of the guide or target.
        lab.funds(relay, 1)
        assert offer(relay) == 0
        if guide == "bypass":
            lab.park(bids[-1][2][1])
        else:
            assert in_place
            # Leave the additional paid output at its actual receiver;
            # never withdraw or replace any target stock on this control.
    split = len(bids)
    offer(target)
    offer(relay)
    thresholds = []
    for _ in range(3):
        top = offer(target)
        if top:
            lab.funds(target, 1)
            assert offer(target) == 0
        thresholds.append(int(bool(top)))
    if in_place:
        assert not any(p[0] == "turn" and p[1][0] == target for p in prep)
        assert starts[target][0] == cut_start[0]
    return dict(
        chart=chart,
        roles=[target, relay, far],
        prep=prep,
        bids=bids,
        source_end=split,
        start=starts,
        books=lab.pages(before),
        price=thresholds,
    )


def acquire(width, sense):
    tickets, cuts = OLD["flight"](width, sense)
    samples = {}
    for label in REL:
        if label in ("L exit", "B exit") and width < 6:
            continue
        cut = cuts[OLD["Y"] if label == "Y" else OLD["P"]]
        for mode in (
            ("loaded", "blank", "replacement")
            if label in ("P", "Y")
            else ("loaded", "blank")
        ):
            for guide in ("forward", "bypass"):
                for sign in ("plus", "minus", "zero"):
                    samples[f"{label}/{mode}/{guide}/{sign}"] = trial(
                        cut, label, mode, guide, sign
                    )
    return dict(flight=tickets, rows=samples)


def acquire_in_place(width, sense):
    tickets, cuts = OLD["flight"](width, sense)
    rows = {}
    for label in ("P", "Y"):
        target = REL[label][0]
        assert all(
            cuts[target].b.stock[i] <= 1
            for i in range(cuts[target].b.a.sink)
            if i != cuts[target].ids[target]
        )
        for mode in ("loaded", "blank", "replacement"):
            for guide in ("forward", "bypass", "bypass parked"):
                for sign in ("plus", "minus", "zero"):
                    rows[f"{label}/{mode}/{guide}/{sign}"] = trial(
                        cuts[target], label, mode, guide, sign, in_place=True
                    )
    return dict(flight=tickets, rows=rows)


if __name__ == "__main__":
    in_place = "--in-place" in sys.argv[1:]
    f = acquire_in_place if in_place else acquire
    mounts = ((6, -1), (7, 1)) if in_place else ((5, 1), (6, -1), (7, 1))
    data = {f"{w}/{s}": f(w, s) for w, s in mounts}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / ("unbroken.json.gz" if in_place else "outlet-and-stock.json.gz")
    if "--record" in sys.argv[1:] and not p.exists():
        with p.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
