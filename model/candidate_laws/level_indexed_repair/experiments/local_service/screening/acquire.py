"""Read the two-gate calibration and routed grants from the v0.1 native journals."""

import argparse
import ctypes
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
sys.path.insert(0, str(LAW))
from continuation import reserve, advance_reserved
from engine import FIELDS, Settlement, View, native
from opening import prepare


def drain(bank, source, held):
    """Service each available unit through to a held receiver or the collector."""
    hand = bank.hand.tolist()
    doors = bank.near.tolist()
    scripts = []
    for _ in range(int(bank.stock[source]) - 1):
        u = source
        while u != bank.a.sink and u not in held:
            side = hand[u]
            scripts.append(u)
            hand[u] = (side + 1) % 3
            u = doors[u][side]
    actions = np.asarray(scripts, dtype=np.int32)
    view = View(*(getattr(bank, name).ctypes.data for name in FIELDS))
    err = native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        actions.ctypes.data,
        len(actions),
    )
    if err:
        raise RuntimeError(f"Native payment sequence rejected ({err})")
    assert bank.hand.tolist() == hand
    assert all(
        bank.stock[u] == 1
        for u in range(bank.a.sink)
        if bank.a.active[u] and u not in held
    )


def exposure(cold, source, dose, release_order, keep_words):
    bank = reserve(cold, {source: dose})
    advance_reserved(bank, {source: dose}, limit=0)
    held = set(release_order)
    begin = bank.credit + bank.debit
    phases = []
    for stage, issuer in enumerate([source, *release_order]):
        if stage:
            held.remove(issuer)
        drain(bank, issuer, held)
        end = bank.credit + bank.debit
        local = [
            bank.words(u)[begin[u] : end[u]] for u in np.flatnonzero(bank.a.active)
        ]
        if keep_words:
            phases.append([v.tobytes().hex() for v in local])
        else:
            # Compact survey. Counts come from the payment books on each side,
            # including all three receiving slots. Full words are kept for
            # both calibrated sources and a fixed held source on each opening.
            phases.append([np.bincount(v & 7, minlength=6).tolist() for v in local])
        begin = end
    bank.advance()
    assert not bank.remaining and bank.settled
    return phases


def acquire(seed):
    cold = Settlement(prepare(0, seed=seed, placement=1, stock=4)).advance()
    n = int(np.count_nonzero(cold.a.active))
    assert n == 38 and cold.a.active[:n].all() and (cold.stock[:n] == 1).all()
    cal = {str(p): exposure(cold, p, 162, [], True)[0] for p in (0, 1)}
    trials = {}
    orders = {"open": [], "0": [0], "1": [1], "01": [0, 1], "10": [1, 0]}
    for dose in (1, 193):
        for s in range(2, n):
            # For the full survey use the per-contact counts at each observer.
            # The pre-enrolled detailed witness is station 2.
            keep = s == 2
            trials[f"{dose}/{s}"] = {
                key: exposure(cold, s, dose, order, keep)
                for key, order in orders.items()
            }
    return dict(
        seed=seed,
        neighbours=np.where(cold.near[:n] == cold.a.sink, n, cold.near[:n]).tolist(),
        receivers=cold.priority[:n].tolist(),
        openingCredits=cold.credit[:n].tolist(),
        openingDebits=cold.debit[:n].tolist(),
        initialHands=cold.hand[:n].tolist(),
        calibration=cal,
        trials=trials,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--seed", type=int, choices=(1879, 1901), required=True)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    raw = json.dumps(acquire(args.seed), separators=(",", ":"), sort_keys=True).encode()
    file = HERE / f"books-{args.seed}.json.gz"
    if args.record:
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(f"Verified 360 held shots and two calibrations on opening {args.seed}.")
