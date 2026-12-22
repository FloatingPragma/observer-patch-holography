"""Two-address calibration with a random orientation only after departure."""

from copy import deepcopy
from fractions import Fraction as F
import gzip
import json
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import event
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ARCHIVE = RECEIPT.with_suffix(".json.gz")
SEED, N = 20261221567, 8192


def fixture():
    loads = np.ones(20, int)
    loads[6], loads[1] = 0, 2
    sim = law.ExponentialRepair(loads, *law.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[[0, 6]] = 7
    sim.energy2 = sim.total()
    sim.check()
    start = event(sim, (0, 6), 0)
    end = [event(sim, (0, 1), b) for b in (0, 1)]
    assert sim.mesh.port[start.index] == 0 and sim.mesh.port[end[0].index] == 1
    U = law.pulse(0, pi / 6)[3:, 3:]
    V = np.array([law.pulse(1, (2 * b - 1) * pi / 6)[3:, 3:] for b in (0, 1)])
    vectors = np.array([(v @ U).conj() for v in V])
    np.testing.assert_allclose(
        abs(vectors[0] @ vectors[1].conj().T) ** 2,
        [[0.75, 0.25], [0.25, 0.75]],
        atol=1e-12,
        rtol=0,
    )
    return sim, start, end, vectors


def compress(result):
    rec, ans = result
    return [rec["outcome"], [a["answer"] for a in ans]]


def generate():
    template, start, end, vectors = fixture()
    symbols, offers, primary, toggles, replica = [
        np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(5)
    ]
    records = []
    for _ in range(N):
        basis, bit = map(int, symbols.integers(2, size=2))
        sim = deepcopy(template)
        sim.hands[6, 3:] = vectors[basis, bit]
        launch = compress(sim.compare(start, primary))
        # No basis or bit is passed to either detector.
        query = int(offers.integers(2))
        other = deepcopy(sim)
        live = compress(sim.compare(end[query], primary))
        flip = int(toggles.integers(2))
        if flip and launch[0] == "odd":
            other.hands[0, 4] *= -1
        null = compress(other.compare(end[query], replica))
        records.append([basis, bit, launch, query, live, flip, null])
    return records


def read(pair, expected):
    outcome, marks = pair
    assert len(marks) >= 2 and all(b in ("ready", "wait") for b in marks[:2])
    if "wait" in marks[:2]:
        assert outcome == "waiting" and len(marks) == 2
        return False
    assert outcome == expected
    k = {"odd": 1, "strict": 2, "insufficient_reserve": 0}[outcome]
    assert len(marks) == 2 + 2 * k
    assert all(i in law.LEVELS for i in marks[2 : 2 + k])
    assert all(i in (0, 3, 4) for i in marks[2 + k :])
    return True


def tally(rows, branch, match):
    counts = dict(no_departure=0, other_setting=0, miss=0, right=0, wrong=0)
    for row in rows:
        b, bit, first, query, _, flip, _ = row
        assert all(i in (0, 1) for i in (b, bit, query, flip))
        sent = read(first, "odd")
        contact = row[branch]
        ok = read(contact, "strict" if sent else "insufficient_reserve")
        if not sent:
            name = "no_departure"
        elif (query == b) != match:
            name = "other_setting"
        elif not ok:
            name = "miss"
        else:
            # Only 1's own native phase label. No reconstructed state.
            guess = int(contact[1][-1] == 4)
            name = "right" if guess == bit else "wrong"
        counts[name] += 1
    total = counts["right"] + counts["wrong"] + counts["miss"]
    value = (counts["right"] - counts["wrong"]) / total
    d = exp((law.GAMMA - 3) / 8)
    predicted = d * (0.75 if branch == 6 else 1 if match else 0.5)
    return dict(
        **counts,
        tested=total,
        score=value,
        predicted=predicted,
        radius99=sqrt(2 * log(200) / total),
    )


def collect():
    sim, _, _, _ = fixture()
    rows = json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    assert len(rows) == N
    results = {
        name: tally(rows, branch, match)
        for name, branch, match in (
            ("live", 4, True),
            ("control", 6, True),
            ("cross", 4, False),
            ("control_cross", 6, False),
        )
    }
    main = results["live"]
    assert main["tested"] + results["cross"]["tested"] + main["no_departure"] == N
    threshold = sqrt(3) / 2
    excess = max(0.0, main["score"] - threshold)
    settings = F(13, 1200) / touch(sim, {0, 1, 6}) * F(13, 600) / touch(sim, {0, 1})
    return dict(
        seed=SEED,
        trials=N,
        address_probability=str(settings),
        departure=exp((law.GAMMA - 3.5) / 8),
        classical=threshold,
        one_sided_bound=exp(-main["tested"] * excess**2 / 2),
        **results,
    )


def verify(replay=False):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if replay:
        assert generate() == json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Delayed choice readings changed")
    return data


if __name__ == "__main__":
    import sys

    print(json.dumps(verify("--replay" in sys.argv), indent=2))
