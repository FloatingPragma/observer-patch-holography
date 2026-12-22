"""Independent draws of tag 4 at 6 conditional on a ninth-question strict exit."""

from copy import deepcopy
from itertools import product
import json
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import sample

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220237
N = 65536


def races(sim):
    """Compete approved quiet turns with the launch clock, then with any 6 question."""
    sharp = [
        sim.readiness_amplitudes(sim.store_levels(i))[0][0 if i == 0 else 4]
        for i in range(20)
    ]
    approved = touched = 0.0
    quiet = []
    for kind, n, weight in zip(
        ("load", "face", "reserve"), (30, 12, 30), law.OFFER_WEIGHTS, strict=True
    ):
        for i, t in product(range(n), range(60 // n)):
            op = law.Opportunity(kind, i, t)
            homes = sim.actors(op)
            rate = weight / 60
            if 6 in homes:
                touched += rate
            if 0 in homes or 6 in homes:
                approved += rate * np.prod([sharp[j] for j in homes])
            elif kind == "load" and 15 in homes:
                rec = deepcopy(sim).apply(op)
                if rec["outcome"] == "quiet":
                    assert homes in ((10, 15), (5, 15))
                    quiet.append(op)
    # The quiet endpoints have the same upper readiness before and after
    # launch. Every disjoint turn preserves that score. At 6 the survival
    # word is independent of these turns, so conditioning on n=9 and strict
    # setting 1 leaves all ten gaps unbiased.
    total = len(quiet) * law.OFFER_WEIGHTS[0] / 60 * sharp[15] ** 2
    rates = np.array([approved] + [touched] * 9)
    return quiet, rates / (rates + total)


def pulse(sim, op):
    port = int(sim.mesh.port[op.index])
    return law.pulse(port, (2 * op.choice - 1) * pi / 6).conj().T


def check(sim, words, work, tag, pw, pt):
    """Use one allowed wait history for each sampled sequence of quiet turns."""
    for i, word in enumerate(words):
        trial = deepcopy(sim)
        for gap in range(10):
            for op in word[gap]:
                rec, _ = trial.compare(op, Branch((0, 0)))
                assert rec["outcome"] == "quiet"
            if gap == 0:
                rec, _ = trial.compare(event(sim, (0, 6), 0), Branch((0, 0, 0, 4)))
                assert rec["outcome"] == "odd"
            elif gap < 9:
                trial.compare(event(sim, (6, 15), 0), Branch((1, 1)))
        rec, a = trial.compare(
            event(sim, (6, 15), 1), Branch((0, 0, work[i], 2, tag[i]))
        )
        assert rec["outcome"] == "strict" and a[4]["home"] == 6
        np.testing.assert_allclose(a[2]["probabilities"], pw[i], rtol=0, atol=1e-12)
        np.testing.assert_allclose(a[4]["probabilities"], pt[i], rtol=0, atol=1e-12)


def panel(a, b):
    rng = np.random.Generator(np.random.Philox([SEED, a, b]))
    loads = np.ones(20, int)
    loads[0] = 2
    loads[[1, 4, 15, a, b]] = 0
    sim = law.ExponentialRepair(loads, *apparatus()[0])
    sim.reserve2[:] = 6
    sim.reserve2[[0, 6]] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    ops, p = races(sim)
    assert len(ops) == 2 * ((a == 10) + (b == 5))
    turns = np.array([pulse(sim, op) for op in ops])
    v = np.repeat(sim.hands[[15]], N, axis=0)
    words = [[[] for _ in range(10)] for _ in range(12)]
    # Independent gaps. The edges share each gap, so the total length is
    # geometric and the next approved edge and bit are uniform at each turn.
    lengths = rng.geometric(p, size=(N, 10)) - 1
    for gap, counts in enumerate(lengths.T):
        for k in range(counts.max()):
            rows = np.flatnonzero(counts > k)
            ix = rng.integers(len(ops), size=len(rows))
            v[rows] = np.einsum("nij,nj->ni", turns[ix], v[rows])
            for i, j in zip(rows[: len(words)], ix[: len(words)], strict=True):
                if i < len(words):
                    words[i][gap].append(ops[j])
    # Strict exchanges the turned upper ray into 6. Sum only the other
    # detector, sampling both the local work label and the native phase.
    v = v @ pulse(sim, event(sim, (6, 15), 1)).T
    work, tag, pw, pt = sample.detect(rng, v)
    check(sim, words, work, tag, pw, pt)
    bins = np.bincount(tag, minlength=5)
    return dict(
        source=a,
        other=b,
        tags=bins.tolist(),
        tag4=float(bins[4] / N),
        pre=int(lengths[:, 0].sum()),
        post=int(lengths[:, 1:].sum()),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    arms = [panel(a, b) for a, b in product((10, 12), (5, 13))]
    x, y, z, w = [a["tag4"] for a in arms]
    se = sqrt(sum(p * (1 - p) for p in (x, y, z, w)) / N)
    return dict(
        seed=SEED,
        per_arm=N,
        sign=1,
        n=9,
        strict_choice=1,
        arms=arms,
        contrast=x - y - z + w,
        standard_error=se,
    )


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    elif sys.argv[1:]:
        raise SystemExit("Use --write to refresh the receipt.")
    else:
        result = verify()
    print(result)
