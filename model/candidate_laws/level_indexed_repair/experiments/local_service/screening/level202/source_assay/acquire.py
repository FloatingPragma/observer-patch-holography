"""Acquire one pulse and a disposable first-door assay on the same native opening."""

import argparse
import ctypes
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from weights import calibration, instrument  # noqa: E402
from find_control import select  # noqa: E402

sys.path.insert(0, str(HERE.parents[4] / "observer_trials"))
from reacquire import field_and_flight  # noqa: E402
from current_mount import measured_edges  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402
from engine import FIELDS, View, native  # noqa: E402


def pay(bank, actions, *, expected=0):
    if not actions:
        return
    sequence = np.asarray(actions, dtype=np.int32)
    view = View(*(getattr(bank, name).ctypes.data for name in FIELDS))
    error = native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        sequence.ctypes.data,
        len(sequence),
    )
    if error != expected:
        raise RuntimeError(f"Native service rejected a payment: {error}")


def changed_books(bank, before):
    after = bank.credit + bank.debit
    return {
        str(u): bank.words(u)[before[u] :].tobytes().hex()
        for u in np.flatnonzero(after != before)
    }


def acquire(control=False, transfer=False):
    ids, edges, _, _, reporters, enrolled = instrument()
    sites = [ids[i] for i in reporters]
    parent = field_and_flight()
    *_, prior = calibration()
    assert parent.fingerprint() == prior["parent"]["postflight"]
    assert measured_edges(parent.a, parent)[:2] == (ids, edges)
    assert (parent.stock[ids] == 1).all()
    opening = parent.credit + parent.debit
    doses = [(None, 0)] + [(s, n) for s in enrolled for n in (1, 2, 3)]
    if control:
        dose, stations, _ = select()
        doses = [(s, dose) for s in stations]
    if transfer:
        dose, stations, _ = select()
        doses = [(s, dose) for s in enrolled if s not in stations]
    trials = []
    for donor, dose in doses:
        pulse = {donor: dose} if dose else {}
        budget = Counter(sites)
        budget.update(pulse)
        bank = reserve(parent, budget)
        advance_reserved(bank, pulse, limit=0)
        if dose:
            assert bank.funding_log[donor, int(opening[donor])][-1] == dose
            assert bank.stock[donor] == 1 + dose
        assert bank.remaining == Counter(sites)
        hands = parent.hand.tolist()
        doors = parent.near
        actions = []
        for _ in range(dose):
            u = donor
            while u not in (0, 5, bank.a.sink):
                k = hands[u]
                actions.append(u)
                hands[u] = (k + 1) % 3
                u = int(doors[u, k])
        pay(bank, actions)
        assert bank.hand.tolist() == hands
        assert all(bank.stock[u] == 1 for u in ids if u not in (0, 5))
        shot = changed_books(bank, opening)
        challenges = {}
        if control:
            for gate in (0, 5):
                copy = reserve(bank, {})
                start = copy.credit + copy.debit
                pay(copy, [gate])
                pay(copy, [gate], expected=8)
                challenges[str(gate)] = changed_books(copy, start)
        before = bank.credit + bank.debit
        advance_reserved(bank, sites, limit=0)
        pay(bank, sites)
        assert not bank.remaining
        probes = changed_books(bank, before)
        trial = dict(donor=donor, dose=dose, shot=shot, assay=probes)
        if control:
            trial["tasks"] = challenges
        trials.append(trial)
    return dict(
        parent=parent.fingerprint(),
        reporters=sites,
        gates=[0, 5],
        openingCredits=parent.credit[[0, 5]].tolist(),
        trials=trials,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    p.add_argument("--control", action="store_true")
    p.add_argument("--transfer", action="store_true")
    args = p.parse_args()
    if args.control and args.transfer:
        p.error("Choose one acquisition")
    if not __debug__:
        p.error("Enable assertions")
    raw = json.dumps(
        acquire(args.control, args.transfer), separators=(",", ":"), sort_keys=True
    ).encode()
    path = HERE / (
        "transfer.json.gz"
        if args.transfer
        else "control.json.gz"
        if args.control
        else "books.json.gz"
    )
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Native gate and first-door books reproduced.")
