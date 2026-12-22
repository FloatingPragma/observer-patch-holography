"""First passage of the observable likelihood ratio at home 3."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from flint import arb, ctx

from ... import candidate as law
from ...quantum.instrument import event
from ..calorimeter import flight
from . import matched_order as setup

ARCHIVE = Path(__file__).with_suffix(".json.gz")
SEED = 202612220828
BOUND = 4096
COPIES = 13


def increment(q, ready):
    assert 3 <= q <= 5
    if ready:
        return (1 - law.GAMMA) / 16
    return math.log(-math.expm1((1 - q) / 16) / -math.expm1((law.GAMMA - q) / 16))


def generate(index):
    arm, copy = divmod(index, COPIES)
    mode = ("long", "half")[arm]
    rng = np.random.default_rng([SEED, arm, copy])
    return release(setup.MATCH[mode], rng, lambda: 1, True)


def release(word, rng, choose, follow, *, sim=None, observe=None):
    if sim is None:
        sim = setup.opening(1, 4)
    rows = []

    def ask(op):
        homes = sim.actors(op)
        row, ans = sim.compare(op, rng)
        mask = sum(
            int(a["answer"] == "ready") << k for k, a in enumerate(ans[: len(homes)])
        )
        data = [
            flight.KINDS.index(op.kind),
            int(op.index),
            int(op.choice),
            mask,
            flight.OUT.index(row["outcome"]),
        ]
        data.extend(int(a["answer"]) for a in ans[len(homes) :])
        if row["outcome"] == "strict":
            assert homes[0] == 3 and homes[1] == 4
        rows.append(data)
        return row, mask

    def approved(op, outcome):
        while True:
            r, _ = ask(op)
            if r["outcome"] != "waiting":
                assert r["outcome"] == outcome
                return

    for letter in word:
        approved(event(sim, (0, 1 if letter == "A" else 4), 1), "odd")
    ask(law.Opportunity("face", 0, 2))
    approved(event(sim, (1, 2), 0, "reserve"), "transferred")
    approved(event(sim, (0, 4), 0), "odd")
    approved(event(sim, (2, 3), 1), "odd")
    approved(event(sim, (3, 4), choose()), "strict")
    if observe is not None:
        observe(sim, rng, ask)
    total = 0.0
    while follow and abs(total) < math.log(BOUND):
        op = law.proposal(rng, sim)
        actors = list(sim.actors(op))
        prices = sim.reserve2[3] / 2
        _, mask = ask(op)
        if 3 in actors:
            total += increment(prices, bool(mask & (1 << actors.index(3))))
    sim.check()
    sim.budget_check()
    return rows


def write():
    with ProcessPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(generate, range(2 * COPIES)))
    body = json.dumps(results, separators=(",", ":")).encode()
    if not ARCHIVE.exists():
        with ARCHIVE.open("xb") as dest:
            dest.write(gzip.compress(body, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == body
    print(sha256(body).hexdigest(), sum(map(len, results)))


DIGEST = "199deaa6e40871c2720f21b2f5715af5d5e7b469b7aa860428b3f29492c92309"


def local_clock(stream, frame):
    # Keep only the participant list, incoming price changes and own reply at 3.
    # No access to the preparation label, setting, phase or other replies.
    q = 7
    log_ratio = arb(0)
    ticks = questions = 0
    paid = None
    stop = arb(BOUND).log()
    gamma = (3 + arb(5).sqrt()) / 2
    for k, i, choice, mask, outcome in stream:
        homes = tuple(frame.actors(law.Opportunity(flight.KINDS[k], i, choice)))
        if 3 not in homes:
            continue
        ready = bool(mask & (1 << homes.index(3)))
        assert 6 <= q <= 10
        d = ((gamma - arb(q) / 2) / 16).exp()
        t = ((1 - arb(q) / 2) / 16).exp()
        assert abs(log_ratio) < stop
        log_ratio += (t / d if ready else (1 - t) / (1 - d)).log()
        ticks += ready
        questions += 1
        result = flight.OUT[outcome]
        if k == 1 and i == 0 and paid is None:
            paid = int(result == "released")
        if result == "transferred":
            q += -1 if homes[choice] == 3 else 1
        if result == "released" and homes[choice] == 3:
            q += 2
    assert log_ratio > stop or log_ratio < -stop
    return dict(
        called=int(log_ratio > stop), ticks=ticks, questions=questions, paid=paid
    )


def read(rows, arm):
    return read_word(rows, setup.MATCH[("long", "half")[arm]], 1, True)


def read_word(rows, word, setting, follow, *, sim=None):
    # Check the preparation and each local register update independently
    # of the clock. No probability field is present in the archive.
    original = sim is None
    if original:
        sim = setup.opening(1, 4)
    plan = [event(sim, (0, 1 if a == "A" else 4), 1) for a in word]
    plan.extend(
        [
            law.Opportunity("face", 0, 2),
            event(sim, (1, 2), 0, "reserve"),
            event(sim, (0, 4), 0),
            event(sim, (2, 3), 1),
            event(sim, (3, 4), setting),
        ]
    )
    step = 0
    start = None
    for z, (kind, index, choice, mask, outcome, *extras) in enumerate(rows):
        op = law.Opportunity(flight.KINDS[kind], index, choice)
        homes = sim.actors(op)
        assert 0 <= mask < 1 << len(homes)
        ok = mask + 1 == 1 << len(homes)
        if step < len(plan):
            assert op == plan[step]
            if ok or op.kind == "face":
                step += 1
        moved = False
        if ok:
            record = sim.apply(op)
            result = record["outcome"]
            moved = record["before"]["load"] != record["after"]["load"]
        else:
            result = "waiting"
        assert result == flight.OUT[outcome]
        assert len(extras) == (4 if result == "strict" else 2 * int(moved))
        if result == "strict":
            assert start is None
            if original:
                assert np.all(sim.load == 1) and sim.reserve2[3] == 7
            start = z + 1
    assert step == len(plan) and start
    if not follow:
        assert start == len(rows)
        return None
    return local_clock(rows[start:], sim)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    body = gzip.decompress(ARCHIVE.read_bytes())
    assert sha256(body).hexdigest() == DIGEST
    cases = json.loads(body)
    assert len(cases) == 2 * COPIES
    with ctx.workprec(128):
        false = arb(COPIES) / BOUND
        miss = (1 - arb(".306") * (1 - 1 / arb(BOUND))) ** COPIES
        assert false < arb(".01") and miss < arb(".01")
        clocks = [read(rows, i // COPIES) for i, rows in enumerate(cases)]
    groups = [clocks[:COPIES], clocks[COPIES:]]
    return dict(
        records=sum(map(len, cases)),
        error=[float(false), float(miss)],
        counts=[sum(r["called"] for r in chunk) for chunk in groups],
        faces=[
            [
                sum(r["paid"] or 0 for r in chunk),
                sum(r["paid"] is not None for r in chunk),
            ]
            for chunk in groups
        ],
        clocks=clocks,
    )


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--replay"]:
        write()
    print(json.dumps(verify(), indent=2))
