"""Follow an unknown polarization through release, two payments and a clock."""

from copy import deepcopy
import gzip
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import hypergeom

from .. import candidate as law
from ..quantum.instrument import event
from ..receipts import same
from . import delayed_choice as test

SEED = 20261221568
RECEIPT = Path(__file__).with_suffix(".json")
ARCHIVE = RECEIPT.with_suffix(".json.gz")


def replay(sim, op, record):
    result = sim.compare(op, recorded_choices=[dict(answer=x) for x in record[1]])
    assert test.compress(result) == record


def generate():
    template, first, last, states = test.fixture()
    arm = (event(template, (1, 2), 0, "reserve"), event(template, (1, 2), 1, "reserve"))
    second = event(template, (2, 9), 0, "reserve")
    third = event(template, (9, 18), 0, "reserve")
    rngs = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(2)]
    archive = []
    for a, bit, launch, b, terminal, _, _ in json.loads(
        gzip.decompress(test.ARCHIVE.read_bytes())
    ):
        sim = deepcopy(template)
        sim.hands[6, 3:] = states[a, bit]
        replay(sim, first, launch)
        replay(sim, last[b], terminal)
        record = []
        for trial, op, rng in zip((sim, deepcopy(sim)), arm, rngs, strict=True):
            track = []
            for ask in (op, second, third):
                rec, replies = trial.compare(ask, rng)
                track.append(
                    [
                        rec["outcome"],
                        rec["before"]["reserve2"],
                        rec["after"]["reserve2"],
                        *[t["answer"] for t in replies],
                    ]
                )
            record.append(track)
        archive.append(record)
    return archive


def at_nine(track):
    """The last two shared events alone give 9's receipt and next local tick."""
    _, to_nine, onward = track
    assert to_nine[1][1] == 6 and onward[1][0] == to_nine[2][1]
    return int(to_nine[2][1] == 7), int(onward[3] == "ready")


def audit(track, live, strict):
    """Verify payment order against opening, including waits and empty donors."""
    donor = 6 + int(strict)
    for k, (status, before, after, left, right) in enumerate(track):
        assert before == [donor, 6] and {left, right} <= {"ready", "wait"}
        funded = donor == 7 and (live or k > 0)
        ok = left == right == "ready"
        expected = "waiting" if not ok else "transferred" if funded else "empty_reserve"
        assert status == expected and after == (
            [6, 7] if status == "transferred" else before
        )
        donor = after[1]


def rate(sample, prediction):
    return dict(
        count=len(sample),
        hits=sum(sample),
        rate=sum(sample) / len(sample),
        predicted=prediction,
        radius99=sqrt(log(200) / (2 * len(sample))),
    )


def gap(lo, hi):
    diff = hi["rate"] - lo["rate"]
    scale = 1 / lo["count"] + 1 / hi["count"]
    tail = hypergeom.sf(
        hi["hits"] - 1, lo["count"] + hi["count"], lo["hits"] + hi["hits"], hi["count"]
    )
    return dict(
        observed=diff,
        predicted=hi["predicted"] - lo["predicted"],
        radius99=sqrt(scale * log(200) / 2),
        one_sided_bound=exp(-2 * max(0, diff) ** 2 / scale),
        one_sided_exact=float(tail),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rows = json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    source = json.loads(gzip.decompress(test.ARCHIVE.read_bytes()))
    assert len(rows) == len(source) == test.N
    d = exp((law.GAMMA - 3) / 16)
    s = exp((law.GAMMA - 3.5) / 16)
    v = exp(-3.5 / 16)
    paid = {}
    ticks = [[], []]
    missed = []
    for trial, (live, null) in zip(source, rows, strict=True):
        a, bit, launch, b, terminal, _, _ = trial
        strict = terminal[0] == "strict"
        assert not strict or launch[0] == "odd"
        hit, tick = at_nine(live)
        ticks[hit].append(tick)
        key = (a == b, bit)
        paid.setdefault(key, []).append((strict, hit))
        if not strict:
            missed.append(hit)
        audit(live, True, strict)
        audit(null, False, strict)
        assert at_nine(null)[0] == 0
    assert not any(missed)
    groups = {}
    for aligned in (True, False):
        all_trials = []
        released = []
        for bit in (0, 1):
            tag4 = bit if aligned else 0.25 + 0.5 * bit
            predicted = d**2 * s * (s - (1 - tag4) * (s - v) / 2)
            records = paid[aligned, bit]
            released.append(rate([h for yes, h in records if yes], predicted))
            all_trials.append(rate([h for _, h in records], predicted * s**2 * d**2))
        groups["aligned" if aligned else "crossed"] = dict(
            released=released,
            all_trials=all_trials,
            release_gap=gap(*released),
            all_gap=gap(*all_trials),
        )
    clock = [rate(ticks[0], d), rate(ticks[1], s)]
    return dict(
        seed=SEED,
        trials=test.N,
        no_release=len(missed),
        reverse_hits=0,
        clock=clock,
        clock_gap=gap(clock[1], clock[0]),
        **groups,
    )


def verify(replay_all=False):
    if replay_all:
        assert generate() == json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Payment follow-up changed")
    return data


if __name__ == "__main__":
    import sys

    print(json.dumps(verify("--replay" in sys.argv), indent=2))
