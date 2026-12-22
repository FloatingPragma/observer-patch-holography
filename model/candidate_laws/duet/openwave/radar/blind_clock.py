"""Read the late choice on the clock at 8, sealing every work and phase reading."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import sys

from flint import arb, ctx
import numpy as np

from ... import candidate as law
from ...quantum.instrument import event
from ..calorimeter.flight import KINDS, OUT
from . import conjugate_check, order_clock, two_bits

SEED = 202612220958
N = 512
ROUNDS = 8
WIDTH = 32
MAX_WAIT = 4
ARCHIVE = Path(__file__).with_suffix(".json.gz")
DIGEST = "60e28d2d7c6d99a07e91f6bdf6a11015bd19648afc3d5261dfabf5df1c32ae8c"


def opening():
    load = np.ones(20, int)
    load[0] = load[8] = 2
    load[2] = 0
    sim = law.ExponentialRepair(load, *law.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    sim.reserve2[[0, 1, 3, 4]] = 7
    sim.energy2 = sim.total()
    sim.check()
    return sim


def plan(sim):
    for edge, b in [((4, 7), 0), ((7, 17), 0), ((8, 17), 1)]:
        yield event(sim, edge, b, "reserve"), "transferred"
    for k in range(2 * ROUNDS - 1):
        for choice in (k % 2, 1 - k % 2):
            yield event(sim, (3, 8), choice), "odd"
        if k % 2 == 0:
            for _ in range(WIDTH):
                yield law.Opportunity("face", 6, 0), "stable"


def observe(sim, rng, ask):
    for op, answer in plan(sim):
        while True:
            record, _ = ask(op)
            result = record["outcome"]
            if result == "waiting" and op.kind != "face":
                continue
            assert result == answer or result == "waiting"
            break


def draw(i, s, n):
    return int(np.random.default_rng([SEED, i, s]).integers(n))


def sample(i):
    rng = np.random.default_rng([SEED, i, 2])
    return order_clock.release(
        two_bits.code(draw(i, 0, 4)),
        rng,
        lambda: draw(i, 1, 2),
        False,
        sim=opening(),
        observe=observe,
    )


def write():
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(sample, range(N), chunksize=4))
    raw = json.dumps(rows, separators=(",", ":")).encode()
    if not ARCHIVE.exists():
        with ARCHIVE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print(sha256(raw).hexdigest(), sum(map(len, rows)), flush=True)


def read_clock(ready):
    assert len(ready) == ROUNDS * WIDTH
    return int(
        all(
            sum(ready[j : j + WIDTH]) >= WIDTH - MAX_WAIT
            for j in range(0, len(ready), WIDTH)
        )
    )


def replay(i, rows):
    x, y = draw(i, 0, 4), draw(i, 1, 2)
    stop = next(j + 1 for j, row in enumerate(rows) if OUT[row[4]] == "strict")
    sim = opening()
    order_clock.read_word(rows[:stop], two_bits.code(x), y, False, sim=sim)
    assert sim.load[8] == 2 and sum(sim.load == 1) == 19
    assert tuple(np.flatnonzero(sim.reserve2 != 6)) == (3, 4)
    assert sim.reserve2[3] == sim.reserve2[4] == 7
    cursor = stop
    marks = []
    moves = 0
    for op, expected in plan(sim):
        actors = sim.actors(op)
        while True:
            kind, index, choice, mask, status, *extra = rows[cursor]
            cursor += 1
            assert (KINDS[kind], index, choice) == (op.kind, op.index, op.choice)
            assert 0 <= mask < 1 << len(actors)
            if op.kind == "face":
                assert actors == (8, 12, 13, 17, 18)
                assert sim.cycles[:, 6] @ sim.electric == 0
                assert sim.reserve2[8] == 6 and sim.load[8] == 1
                marks.append(mask & 1)
            if mask + 1 == 1 << len(actors):
                record = sim.apply(op)
                assert OUT[status] == record["outcome"] == expected
                moved = record["before"]["load"] != record["after"]["load"]
                assert len(extra) == 2 * int(moved)
                if moved:
                    assert extra[0] in law.LEVELS and extra[1] in range(5)
                    moves += 1
                    assert record["after"]["reserve2"] == [7 - moves % 2] * 2
                break
            assert OUT[status] == "waiting" and not extra
            if op.kind == "face":
                break
    assert cursor == len(rows) and moves == 2 * ROUNDS - 1
    guess = read_clock(marks)
    return two_bits.bit(x, y), guess, sum(marks)


def bound():
    assert law.BETA == 1 / 16
    gamma = (3 + arb(5).sqrt()) / 2

    def fast(g):
        p = ((g - 3) / 16).exp()
        return sum(
            comb(WIDTH, j) * (1 - p) ** j * p ** (WIDTH - j)
            for j in range(MAX_WAIT + 1)
        )

    a, b, d = [fast(g) for g in (arb(0), arb(1), gamma)]
    assert b > (a + d) / 2 and d > b
    pulses = conjugate_check.pulses()
    p = []
    for x in range(4):
        for y in range(2):
            u = (
                pulses[0, 1 - 2 * y]
                * pulses[1, -1]
                * two_bits.turn(two_bits.code(x), pulses)
            )
            v = abs(u[1, 1]) ** 2
            p.append(v if two_bits.bit(x, y) else 1 - v)
    assert all(sum(p[y::2]) > 2 for y in range(2))
    gain = sum(p) / 8 - arb(1) / 2
    lower = arb(1) / 2 + gain * (d**ROUNDS - b**ROUNDS)
    assert lower > arb(".8210")
    return dict(
        fast=list(map(float, (a, b, d))),
        true_fast=float(d**ROUNDS),
        false_fast_max=float(b**ROUNDS),
        lower=float(lower),
        sector_max=float(arb(1) / 2 + gain / 2),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    raw = gzip.decompress(ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    trials = json.loads(raw)
    assert len(trials) == N
    scored = [replay(i, rows) for i, rows in enumerate(trials)]
    counts = [
        [sum(int((x, y) == t[:2]) for t in scored) for y in range(2)] for x in range(2)
    ]
    hits = counts[0][0] + counts[1][1]
    tail = sum(comb(N, k) * 3**k for k in range(hits, N + 1)) / 4**N
    with ctx.workprec(192):
        return dict(
            **bound(),
            hits=hits,
            trials=N,
            table=counts,
            tail=tail,
            records=sum(map(len, trials)),
            ticks=sum(t[2] for t in scored),
        )


if __name__ == "__main__":
    if sys.argv[1:] == ["--regenerate"]:
        write()
    print(json.dumps(verify(), indent=2))
