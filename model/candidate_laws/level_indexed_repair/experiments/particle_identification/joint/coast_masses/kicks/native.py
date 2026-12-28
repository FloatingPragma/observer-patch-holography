"""Acquire seven calibrated doses, one held dose and two zero-dose hand controls."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[2]
sys.path.insert(0, str(PARTICLES))
from sphere202 import Settlement, distances, front_opening, peers  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402

LAB = runpy.run_path(str(PARTICLES / "matter/signed/repeated_incidence/acquire.py"))
mounted, counts, delta = (LAB[name] for name in ("mounted", "counts", "delta"))
CALLER, TARGET, DRIVER, CLOCK = 2035, 2044, 2021, 2038


def capacities(bank, target):
    fork = reserve(bank, {target: 1})
    before = counts(fork)
    status = []
    while (result := int(mounted(fork, [target]))) == 0:
        status.append(result)
        assert len(status) <= 7
    assert result == 8
    first = delta(fork, before)
    before = counts(fork)
    advance_reserved(fork, {target: 1}, limit=0)
    status.extend((result, int(mounted(fork, [target])), int(mounted(fork, [target]))))
    return dict(status=status, unassisted=first, unit=delta(fork, before))


def trial(mesh, loc, dose, spend, shift):
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    for u in (CALLER, TARGET, DRIVER, CLOCK):
        stock[loc(u)] = 1
    hand[loc(TARGET)] = (peers(TARGET).index(CALLER) + shift) % 3
    cold = Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    assert cold.settled and not counts(cold).any()
    w, t, k, p = map(loc, (CALLER, TARGET, DRIVER, CLOCK))
    budgets = {w: 6, t: 4, p: 18}
    bank = reserve(cold, {**budgets, k: 3 * dose})
    advance_reserved(bank, {k: 3 * dose}, limit=0)
    before = counts(bank)
    for _ in range(dose):
        assert mounted(bank, [k] * 3) == 0
        if spend:
            assert mounted(bank, [t]) == 0
    prep = delta(bank, before)
    assay = capacities(bank, t)

    before = counts(bank)
    advance_reserved(bank, budgets, limit=0)
    for _ in range(2):
        assert mounted(bank, [w] * 3) == 0
        for _attempt in range(3):
            assert mounted(bank, [p] * 3) == 0
            start = bank.credit[w]
            assert mounted(bank, [t]) == 0
            if bank.credit[w] > start:
                break
        else:
            raise AssertionError("Three target issues failed to reach the caller")
    inquiry = delta(bank, before)
    grants = [
        [2 * mesh.names[i // 2] + i % 2, version, list(values)]
        for (i, version), values in bank.funding_log.items()
    ]
    return dict(prepare=prep, assay=assay, inquiry=inquiry, grants=sorted(grants))


def acquire(radius):
    mesh, loc = front_opening(radius)
    instruments = (CALLER, TARGET, DRIVER, CLOCK)
    touched = {*instruments, *(v for u in instruments for v in peers(u))}
    roster = {str(u): peers(u) for u in sorted(touched)}
    for u in touched:
        assert distances(radius)[u // 2] < radius - 1
        assert list(mesh.near[loc(u)]) == [loc(v) for v in peers(u)]
        assert list(mesh.priority[loc(u)]) == [loc(v) for v in sorted(peers(u))]
    records = {}
    for dose in range(8):
        for mode in ("spend", "store"):
            records[f"{mode}/{dose}/0"] = trial(mesh, loc, dose, mode == "spend", 0)
    for shift in (1, 2):
        records[f"spend/0/{shift}"] = trial(mesh, loc, 0, True, shift)
    return dict(roster=roster, cases=records)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = acquire(12)
    assert result == acquire(13)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "18 paid-dose preparations and work assays reproduced on both Level 202 collars."
    )
