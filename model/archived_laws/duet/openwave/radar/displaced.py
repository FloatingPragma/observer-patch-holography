"""The first departure at home 8, with both meeting records sealed."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
from flint import arb, ctx

from ... import candidate as law
from ...quantum.instrument import event
from ..calorimeter.flight import KINDS, OUT
from . import conjugate_check, order_clock, two_bits

ARCHIVE = Path(__file__).with_suffix(".json.gz")
DIGEST = "b3497d1cfd67cbbd9f00159c57c332ee79e889eb8da622baff4d163100809519"
LIMIT = 192
N = 1024
SEED = 202612220927


def opening():
    loads = np.ones(20, int)
    loads[[0, 8]] = 2
    loads[2] = 0
    sim = law.ExponentialRepair(loads, *law.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    sim.reserve2[[0, 1, 2, 3, 4, 8, 17, 18]] = [12, 7, 80, 81, 7, 9, 246, 246]
    assert sim.reserve2.sum() == len(loads) * law.INITIAL2
    sim.check()
    return sim


def draw(i, stream, high):
    return int(np.random.default_rng([SEED, i, stream]).integers(high))


def observe(sim, rng, ask):
    questions = 0
    while questions < LIMIT:
        op = law.proposal(rng, sim)
        ask(op)
        if 8 in sim.actors(op):
            questions += 1
            if sim.load[8] == 1:
                break


def sample(i):
    x = draw(i, 0, 4)
    rng = np.random.default_rng([SEED, i, 2])
    return order_clock.release(
        two_bits.code(x),
        rng,
        lambda: draw(i, 1, 2),
        False,
        sim=opening(),
        observe=observe,
    )


def write():
    with ProcessPoolExecutor(max_workers=3) as pool:
        streams = list(pool.map(sample, range(N), chunksize=4))
    body = json.dumps(streams, separators=(",", ":")).encode()
    if not ARCHIVE.exists():
        with ARCHIVE.open("xb") as dest:
            dest.write(gzip.compress(body, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == body
    print(sha256(body).hexdigest(), sum(map(len, streams)))


def guarantee():
    """Bound the mean score over uniform questions, counting all releases."""
    frame = opening()
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10) and law.BETA == 1 / 16
    assert len(frame.mesh.pair) == 30 and len(frame.face_homes) == 12
    assert all(len(f) == 5 for f in frame.face_homes)
    assert sum(8 in f for f in frame.face_homes) == 3
    for h, expected in [(8, {3, 17, 18}), (3, {2, 4, 8})]:
        assert {int(t) for edge in frame.mesh.pair if h in edge for t in edge} - {
            h
        } == expected
    edge = event(frame, (3, 8), 0).index
    assert frame.mesh.port[edge] == 0
    assert law.balanced(1, 2, 0) == (1, 2) and law.balanced(1, 2, 1) == (2, 1)
    for pair, choice in [((1, 2), 0), ((0, 4), 0), ((2, 3), 1), ((3, 4), 0)]:
        frame.apply(event(frame, pair, choice, "reserve" if pair == (1, 2) else "load"))
    for amount in (1, 0):
        scores = 2 * abs(frame.cycles.T @ frame.electric) - (frame.cycles**2).sum(
            axis=0
        )
        assert np.maximum(scores, 0).tolist() == [amount] + [0] * 11
        assert frame.electric[edge] == 0
        if amount:
            frame.apply(law.Opportunity("face", 0, 3))
    # The upper bound on the sum and both lower bounds retain funding.
    # i counts net halves sent from 8 to 3. j is external change at 3.
    for i in range(-3, 3):
        for j in range(-2, 3):
            frame.reserve2[3], frame.reserve2[8] = 14 + i + j, 9 - i
            assert (
                min(frame.load_branch(edge, b)[k] for b in (0, 1) for k in (3, 4)) >= 6
            )
            frame.reserve2[3] -= 2
            assert (
                min(frame.load_branch(edge, b)[k] for b in (0, 1) for k in (3, 4)) >= 6
            )
    pulses = conjugate_check.pulses()
    p = []
    for x in range(4):
        for y in (0, 1):
            u = (
                pulses[0, 1 - 2 * y]
                * pulses[1, -1]
                * two_bits.turn(two_bits.code(x), pulses)
            )
            v = abs(u[1, 1]) ** 2
            p.append(v if two_bits.bit(x, y) else 1 - v)
    # Each requested bit has positive signed advantage.
    assert all(sum(p[y::2]) > 2 for y in (0, 1))
    gain = sum(p) / 8 - arb(1) / 2
    c = arb(3).sqrt() / 2
    r = arb(5).sqrt()
    avg_cos = (2 * c - arb(1) / 2) / (5 - 4 * c)
    contrast = 1 - 3 * (1 + 1 / r) * (1 - avg_cos) / 8
    gamma = (3 + r) / 2
    hazard = arb(13) / 1200 * ((2 * gamma - arb(25) / 2) / 16).exp()
    cheap = ((gamma - 39) / 16).exp()
    b = arb(17) / 300 * ((gamma - 123) / 16).exp()
    a = cheap / 50
    risks = [
        b / (hazard + b),
        (a / (hazard + a)) ** 3,
        (arb(4) / 17) ** 3,
        (1 - hazard * 1200 / 165) ** LIMIT,
    ]
    quiet = arb(3) / 4 * (1 - c) * arb(13) / 300 * cheap / hazard
    initial = arb(1) / 2 + gain * (contrast - quiet - 3 * sum(risks) / 2)
    assert initial > arb(".76511518")
    # Sharpen the third risk. A back-and-forth transfer undoes itself.
    root = (17 - arb(273).sqrt()) / 4
    assert 0 < root < 1 and abs(17 * root - 2 - 2 * root**2) < arb("1e-45")
    risks[2] = root**3 + root**4
    axial = (1 - 1 / r) / 2
    contraction = (axial + (1 - axial) / (5 - 4 * c)).sqrt()
    lower = arb(1) / 2 + gain * (contrast - quiet * contraction - 3 * sum(risks) / 2)
    assert lower > arb(".7737")
    return dict(
        ideal=float(contrast),
        initial=float(initial),
        contraction=float(contraction),
        quiet=float(quiet),
        risks=list(map(float, risks)),
        lower=float(lower),
        scrambled_max=float(arb(1) / 2 + gain / 4),
    )


def local_guess(page):
    # Each entry is an incident question. The only extra data are this
    # observer's received tag and the partner named on that question.
    assert 1 <= len(page) <= LIMIT
    assert all(tag is None for _, tag in page[:-1])
    partner, tag = page[-1]
    assert tag is not None or len(page) == LIMIT
    return int(partner == 3 and tag == 4)


def read(i, rows):
    x, y = draw(i, 0, 4), draw(i, 1, 2)
    sim = opening()
    n = next(j + 1 for j, row in enumerate(rows) if OUT[row[4]] == "strict")
    order_clock.read_word(rows[:n], two_bits.code(x), y, False, sim=sim)
    assert sim.load[8] == 2 and sum(sim.load == 1) == 19
    assert list(sim.reserve2[[0, 1, 2, 3, 4, 8, 17, 18]]) == [
        6,
        6,
        80,
        12,
        81,
        9,
        246,
        246,
    ]
    page = []
    for kind, index, choice, mask, outcome, *tags in rows[n:]:
        op = law.Opportunity(KINDS[kind], index, choice)
        homes = sim.actors(op)
        assert 0 <= mask < 1 << len(homes)
        result = sim.apply(op)["outcome"] if mask + 1 == 1 << len(homes) else "waiting"
        assert result == OUT[outcome]
        assert len(tags) == 2 * int(sim.load[8] == 1)
        if 8 in homes:
            partner = None
            tag = None
            if tags:
                assert result == "odd" and tags[0] in law.LEVELS and tags[1] in range(5)
                partner = homes[1 - homes.index(8)]
                tag = tags[1]
            page.append((partner, tag))
    guess = local_guess(page)
    return guess == two_bits.bit(x, y), page[-1][0], len(page)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with ctx.workprec(192):
        proof = guarantee()
    body = gzip.decompress(ARCHIVE.read_bytes())
    assert sha256(body).hexdigest() == DIGEST
    trials = json.loads(body)
    assert len(trials) == N
    data = [read(i, rows) for i, rows in enumerate(trials)]
    hits = sum(int(r[0]) for r in data)
    tail = sum(comb(N, k) * 3**k for k in range(hits, N + 1)) / 4**N
    return dict(
        **proof,
        records=sum(map(len, trials)),
        hits=hits,
        trials=N,
        tail=tail,
        contacts=sum(r[1] == 3 for r in data),
        timeouts=sum(r[1] is None for r in data),
        questions=sum(r[2] for r in data),
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["--regenerate"]:
        write()
    print(json.dumps(verify(), indent=2))
