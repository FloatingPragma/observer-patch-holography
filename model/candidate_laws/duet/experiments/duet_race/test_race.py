"""Check the gate including coherent inputs, matched controls and finite shared time."""

from copy import deepcopy
import gzip
from itertools import product
import json

import numpy as np

from model.candidate_laws.duet.quantum.instrument import Branch
from model.candidate_laws.duet.receipts import same
from . import balance, gradient, reader, release, star
from .candidate import Race, duet


def test_replay_and_estimate():
    digest, rows = reader.books()
    assert digest == "c3e4ea188a143423828478f93c965786adaeb342fbb575b8b05d35b56020730c"
    for i in (0, 3, 644, 1285):
        _, suffix = release.one((4, i))
        assert suffix == rows[i]
    report = reader.evaluate()
    assert same(report, json.loads(reader.REPORT.read_text(encoding="utf-8")))
    assert report["interval"][0] <= report["expected"] <= report["interval"][1]
    assert abs(report["predicted"] - report["held"]) < report["held_error"]
    stripped = [[row[:2] for row in tape] for tape in rows]
    assert reader.marks_only(stripped) == report["marks"]


def test_reverse_and_audit_funded_transfers():
    measured = gradient.evaluate()
    assert same(measured, json.loads(gradient.REPORT.read_text(encoding="utf-8")))
    assert measured["sha256"] == "015dee62bc37d868e989ef4c5f6721c328ef86cb16732d07df455722bfccfe78"
    assert 0.5 < measured["interval"][0] < measured["predicted"] < measured["interval"][1]
    assert measured["clock_gain"] > 10
    data = json.loads(gzip.decompress(star.ARCHIVE.read_bytes()))
    assert data[0] == list(star.one(0))
    # Independent direction check, using actual credits instead of donor bits.
    tally = np.zeros((8, 2), int)
    to_zero = 0
    ready = np.zeros((2, 2), int)
    net = 0
    for i, (_, tape) in enumerate(data):
        centre = i % 2
        start = tape[0][2 + centre]
        net += tape[-1][4 + centre] - start
        for row in tape:
            ready[centre, 0] += row[1] in (1, 3)
            ready[centre, 1] += row[1] in (2, 3)
            change = row[4 + centre] - row[2 + centre]
            if change and min(row[2:4]) > 6:
                tally[i % 8, int(change > 0)] += 1
                to_zero += row[4] > row[2]
    np.testing.assert_array_equal(tally, measured["both"])
    assert net == -240
    assert measured["to_zero"] == to_zero == 236854
    assert measured["versus_address"] > 12
    for h, result in enumerate(measured["roles"]):
        np.testing.assert_array_equal(ready[:, h], np.add(result["donor"], result["reference"]))
        assert result["predicted"][h] < result["predicted"][1 - h] < 0.5
        assert result["versus_fair"] > 70
        assert result["versus_fixed"] < np.log(100)


def test_direction_after_every_readiness_pair():
    graph = release.launch.apparatus()[0]
    loads = np.ones(20, int)
    loads[:2] = 2, 0
    sim = Race(loads, *graph)
    sim.reserve2[:] = 7
    sim.energy2 = sim.total()
    stop = duet.Opportunity("load", sim.mesh.pair.tolist().index([0, 1]), 0)
    assert sim.compare(stop, Branch((0, 0)))[0]["outcome"] == "strict"
    sim.publish(sim.electric.tolist())
    m = reader.profile()
    np.testing.assert_allclose(sim.quote, m, atol=1e-14)
    # A calculation on the law. Allow a new hand preparation at each site.
    rng = np.random.default_rng(42)
    rays = rng.normal(size=(20, 5)) + 1j * rng.normal(size=(20, 5))
    sim.hands[:] = rays / np.linalg.norm(rays, axis=1, keepdims=True)
    for edge, (i, j) in enumerate(sim.mesh.pair):
        for bit, answers in product(range(2), product(range(2), repeat=2)):
            trial = deepcopy(sim)
            op = duet.Opportunity("reserve", edge, bit)
            record, replies = trial.compare(op, Branch(answers))
            assert record["outcome"] == ("waiting" if any(answers) else "transferred")
            assert "posted" in replies[bit] and "posted" not in replies[1 - bit]
            # Test the next offer using the post-answer rays for *both*
            # hypothetical orientations. No score or price matching.
            weight = []
            for payer in (0, 1):
                copy = deepcopy(trial)
                _, ans = copy.compare(duet.Opportunity("reserve", edge, payer), Branch((0, 0)))
                weight.append(np.prod([a["probabilities"][0] for a in ans]))
            np.testing.assert_allclose(
                weight[0] / weight[1], np.exp((m[j] - m[i]) / 32), rtol=0, atol=2e-12
            )


def test_tallies_against_explicit_words():
    for supply in (1, 2, 3):
        p, moments = 0.63, np.zeros(2)
        for word in product((0, 1), repeat=7):
            amount, total, weight = 1, 0, 1.0
            for bit in word:
                amount = max(0, min(supply, amount + 2 * bit - 1))
                total += amount
                weight *= p if bit else 1 - p
            moments += weight * np.array([total, total**2])
        mean, var, _ = balance.occupation(supply, 7, p)
        np.testing.assert_allclose((mean, var), (moments[0], moments[1] - moments[0] ** 2))
