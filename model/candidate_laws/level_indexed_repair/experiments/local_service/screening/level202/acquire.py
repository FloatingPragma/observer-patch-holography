"""Reacquire ordinary native payments with two eligible issuers held back."""

import argparse
from array import array
import ctypes
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from forecast import DOSE, GATES, SOURCES, calibration

LAW = HERE.parents[3]
sys.path.insert(0, str(LAW / "observer_trials"))
from reacquire import field_and_flight
from current_mount import measured_edges
from continuation import advance_reserved, reserve
from engine import FIELDS, View, native


def routed(bank, source, held, physical):
    """Generate legal ordinary payer visits, bounded in memory. C records each ticket."""
    near = bank.near.tolist()
    hands = bank.hand.tolist()
    count = int(bank.stock[source]) - 1
    actions = array("i")
    assert actions.itemsize == 4
    view = View(*(getattr(bank, name).ctypes.data for name in FIELDS))

    def submit():
        if actions:
            err = native().mounted(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                actions.buffer_info()[0],
                len(actions),
            )
            if err:
                raise RuntimeError(f"Native mounted payer rejected: {err}")
            del actions[:]

    start = bank.credit + bank.debit
    debits = int(bank.debit.sum())
    for _ in range(count):
        u = source
        while u != bank.a.sink and u not in held:
            actions.append(u)
            side = hands[u]
            hands[u] = (side + 1) % 3
            u = near[u][side]
            if len(actions) >= 65536:
                submit()
    submit()
    assert hands == bank.hand.tolist()
    assert all(bank.stock[u] == 1 for u in physical if u not in held)
    end = bank.credit + bank.debit
    rows, books = [], {}
    selected = set(GATES).union(*(near[h] for h in GATES))
    for u in physical:
        local = bank.words(u)[start[u] : end[u]]
        rows.append(np.bincount(local & 7, minlength=6).tolist())
        if u in selected:
            books[str(u)] = local.tobytes().hex()
    return dict(
        source=source,
        units=count,
        held=sorted(held),
        counts=rows,
        gateNeighbourBooks=books,
        nativeIssues=int(bank.debit.sum()) - debits,
        gateEndCredits=bank.credit[list(GATES)].tolist(),
    )


def run():
    ids, edges, _, _, _, _, prior = calibration()
    parent = field_and_flight()
    assert parent.fingerprint() == prior["parent"]["postflight"]
    leaves, roster, coverage = measured_edges(parent.a, parent)
    assert leaves == ids and roster == edges and coverage == prior["coverage"]
    initial_hand = []
    for u in ids:
        words = parent.words(u) & 7
        paid = words[words < 3]
        initial_hand.append((int(paid[-1]) + 1) % 3)
    assert initial_hand == parent.hand[ids].tolist() and (parent.stock[ids] == 1).all()
    trials = []
    for source, dose in [(s, DOSE) for s in SOURCES] + [(3, 0)]:
        control = {}
        for order in [(5, 0), (0, 5), (0,), (5,)] if dose else [(5, 0)]:
            bank = reserve(parent, {source: dose})
            pre = int(bank.debit[source] + bank.credit[source])
            advance_reserved(bank, {source: dose}, limit=0)
            assert not bank.remaining and bank.stock[source] == 1 + dose
            assert bank.debit[source] + bank.credit[source] == pre
            if dose:
                assert bank.funding_log[source, pre][-1] == dose
            held = set(order)
            stages = [routed(bank, source, held, ids)]
            for opener in order:
                held.remove(opener)
                stages.append(routed(bank, opener, held, ids))
            bank.advance()
            assert bank.settled and bank.stock[-1] - parent.stock[-1] == dose
            digest = sha256(
                (bank.sent[ids] - parent.sent[ids]).astype("<i8").tobytes()
            ).hexdigest()
            control[order] = digest
            trials.append(
                dict(
                    source=source,
                    dose=dose,
                    grantAtLocalVersion=pre,
                    release=list(order),
                    phases=stages,
                    finalDoorDigest=digest,
                )
            )
        assert len(set(control.values())) == 1
    return dict(
        parentDigest=parent.fingerprint(),
        calibration=coverage,
        gates=list(GATES),
        openingHand=initial_hand,
        openingGateCredits=parent.credit[list(GATES)].tolist(),
        openingSourceVersions={
            str(u): int(parent.debit[u] + parent.credit[u]) for u in SOURCES
        },
        priority=parent.priority[ids].tolist(),
        trials=trials,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(run(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Nine native bounded Level 202 exposures and every staged release reproduced."
    )
