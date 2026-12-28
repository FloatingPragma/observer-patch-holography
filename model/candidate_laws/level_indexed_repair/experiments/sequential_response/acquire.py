"""Acquire the physically switched observer-2 midpoint probe under native service."""

import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[1]
sys.path.insert(0, str(CANDIDATE))
sys.path.insert(0, str(CANDIDATE / "observer_trials"))
from engine import Settlement, prepare
from continuation import reserve, advance_reserved
from tickets import follow

HOME = 2
DONORS = (9, 4, 25, 12)
QUERIES = (2, 1, 7)
BIT = 16


def version(bank, u):
    return int(bank.credit[u] + bank.debit[u])


def settle(bank, u):
    out = reserve(bank, [u])
    advance_reserved(out, [u])
    assert out.settled
    return out


def projection(original, test, opening=None):
    for k in (
        "near",
        "priority",
        "stock",
        "hand",
        "sent",
        "credit",
        "debit",
        "progress",
    ):
        assert np.array_equal(getattr(original, k), getattr(test, k)), k
    assert np.array_equal(original.mask & 15, test.mask & 15)
    for u in np.flatnonzero(test.a.active):
        i = version(opening, u) if opening else 0
        assert np.array_equal(original.words(u)[i:] & 127, test.words(u)[i:] & 127)


def records(start, end):
    return {
        str(u): dict(
            near=start.near[u].tolist(),
            priority=start.priority[u].tolist(),
            sent=start.sent[u].tolist(),
            credit=int(start.credit[u]),
            debit=int(start.debit[u]),
            words=end.words(u)[version(start, u) :].tobytes().hex(),
        )
        for u in np.flatnonzero(start.a.active)
    }


def marks(bank, start):
    initial = version(start, HOME)
    credit = int(start.credit[HOME])
    readings = []
    for i, b in enumerate(bank.words(HOME)[initial:].tolist(), initial + 1):
        if (b & 7) >= 3:
            credit += 1
            readings.append(
                dict(entry=i, credit=credit, plus=(b & 7) == 3, marked=bool(b & 128))
            )
    return readings


def gate(start, query, choice):
    trial = reserve(start, [query])
    advance_reserved(trial, [query], limit=0)
    target = int(start.credit[HOME]) + 2
    while not trial.settled and int(trial.credit[HOME]) < target:
        advance_reserved(trial, limit=1)
    if int(trial.credit[HOME]) < target:
        return trial, None
    assert int(trial.credit[HOME]) == target
    latest = int(trial.words(HOME)[-1]) & 7
    assert latest in (3, 4, 5) and not (int(trial.mask[HOME]) & BIT)
    do_write = (choice == "positive" and latest == 3) or (
        choice == "complement" and latest != 3
    )
    if do_write:
        trial.mask[HOME] |= BIT
    return trial, dict(
        entry=version(trial, HOME), credit=target, positive=latest == 3, fired=do_write
    )


def active(opening, query):
    mid, trigger = gate(opening, query, "positive")
    if not trigger:
        return None
    pre = int(mid.debit[HOME])
    while int(mid.debit[HOME]) == pre:
        assert not mid.settled
        advance_reserved(mid, limit=1)
    x = int(mid.near[HOME, int(mid.words(HOME)[-1]) & 7])
    if x == mid.a.sink:
        return {"triggerToCollector": True}
    # The preceding trigger, debit, and neighbourhood suffice to place this intervention.
    assert np.count_nonzero(mid.stock[:-1] - mid.a.active[:-1]) == 1
    assert mid.stock[x] == 2 and mid.stock[HOME] == 1
    first = reserve(mid, [HOME])
    advance_reserved(first, [HOME])
    late = reserve(mid, [HOME])
    advance_reserved(late)
    late_read = marks(late, mid)
    advance_reserved(late, [HOME])
    twins = {}
    people = [("original", x), ("reference", HOME)]
    local = records(mid, first)
    for name, source in people:
        trail = follow(dict(local=local, grants=[x, HOME]), mid.a.sink, source)
        returned = [
            t["receipt"]
            for t in trail["route"]
            if t["receipt"] and t["receipt"]["site"] == HOME
        ]
        twins[name] = dict(
            firstReturn=returned[0] if returned else None,
            end=trail["end"],
            at=trail["at"],
        )
    return dict(
        trigger=trigger,
        originalAt=x,
        extraAt=HOME,
        pair=twins,
        own=marks(first, mid)[:3],
        late=late_read[:1],
        suffix=local,
        lateTerminalStock=int(late.stock[late.a.sink]),
        activeTerminalStock=int(first.stock[first.a.sink]),
    )


def exposure(ordinary, blank, query):
    baseline = settle(ordinary, query)
    result = {}
    for setting in ("disabled", "positive", "complement"):
        t, trig = gate(blank, query, setting)
        advance_reserved(t)
        projection(baseline, t, blank)
        result[setting] = dict(trigger=trig, sites=records(blank, t))
    return dict(settings=result, funded=active(blank, query))


def acquire():
    rows = []
    for seed in (1478, 1477):
        ordinary = Settlement(prepare(0, seed=seed)).advance()
        blank = Settlement(prepare(0, seed=seed, mute_fifth=True)).advance()
        projection(ordinary, blank)
        assert not np.any(blank.mask & BIT)
        for d in DONORS:
            original = settle(ordinary, d)
            reserved = settle(blank, d)
            projection(original, reserved)
            for q in QUERIES:
                rows.append(
                    dict(
                        seed=seed,
                        donor=d,
                        query=q,
                        sink=blank.a.sink,
                        **exposure(original, reserved, q)
                    )
                )
    return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    datum = acquire()
    raw = json.dumps(datum, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if args.record:
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(out.read_bytes())
    print("Verified", len(datum), "native exposures on two whole-sphere openings.")
