"""Test a fixed train of releases as an operational readout of the prepared medium."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import (
    advance_reserved,
    cold_bank,
    encode,
    paying_sides,
    readers,
    reserve,
    settle,
)
from check import calibrate, load

DOSE = 57


def observe(seed):
    cold = cold_bank(seed)
    outlets, sides = readers(cold)
    rows = load(seed)["entries"]
    rules = calibrate(rows)
    result = []
    for i, j, key, _, _, _ in rows:
        base = settle(cold, {0: i, 1: j})
        assert paying_sides(base) == key
        bank = reserve(base, {0: DOSE})
        trace = []
        expected = key
        for _ in range(DOSE):
            paid = bank.sent[outlets, sides].copy()
            prior = int(bank.credit[0])
            first = prior + int(bank.debit[0])
            advance_reserved(bank, [0])
            assert bank.settled and bank.funding_log[0, first][-1] == 1
            delta = bank.sent[outlets, sides] - paid
            (dest,) = np.flatnonzero(delta)
            assert delta[dest] == 1 and delta.sum() == 1
            predicted, expected = rules[expected][1]
            assert predicted == dest
            ticks = int(bank.credit[0]) - prior
            assert np.count_nonzero((bank.words(0)[first:] & 7) >= 3) == ticks
            trace.append([int(outlets[dest]), ticks])
        assert paying_sides(bank) == expected
        result.append([i, j, trace])
    return dict(seed=seed, source=0, dose=DOSE, traces=result)


def shortest(series):
    assert len(series) > 1
    old = tuple(list(series)[:2])
    prev_size = 1
    for n in range(1, DOSE + 1):
        keys = {}
        collision = None
        for label, seq in series.items():
            word = seq[:n]
            if word in keys:
                collision = (keys[word], label)
            keys[word] = label
        if len(keys) == len(series):
            return dict(
                pulses=n,
                distinct=len(keys),
                previousDistinct=prev_size,
                previousCollision=old,
                firstDifference=[series[k][n - 1] for k in old],
            )
        old = collision
        prev_size = len(keys)
    return dict(pulses=DOSE, distinct=len(keys))


def report(samples):
    reads = {
        tuple([run["seed"], i, j]): trace
        for run in samples
        for i, j, trace in run["traces"]
    }
    loc = {k: tuple(t for _, t in v) for k, v in reads.items()}
    joint = {k: tuple(s for s, t in v) for k, v in reads.items()}
    at36 = {k: tuple(int(s == 36) for s, t in v) for k, v in reads.items()}
    return {
        k: shortest(series)
        for k, series in [
            ("sourceCredits", loc),
            ("outletNames", joint),
            ("outlet36", at36),
        ]
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", type=int, choices=(1879, 1901))
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if args.seed:
        raw = encode(observe(args.seed))
        p = HERE / f"probes-{args.seed}.json.gz"
        if args.record:
            p.write_bytes(gzip.compress(raw, mtime=0))
        else:
            assert gzip.decompress(p.read_bytes()) == raw
        print(args.seed, sha256(raw).hexdigest())
    else:
        samples = [
            json.loads(gzip.decompress((HERE / f"probes-{seed}.json.gz").read_bytes()))
            for seed in (1879, 1901)
        ]
        readings = report(samples)
        raw = json.dumps(readings, indent=2) + "\n"
        path = HERE / "probe-readings.json"
        if args.record:
            path.write_text(raw)
        else:
            assert path.read_text() == raw
        print(readings)
