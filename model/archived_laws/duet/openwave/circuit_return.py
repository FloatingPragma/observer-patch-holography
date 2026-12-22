"""A repeated comparison on the surviving vacancy with no fresh ground inputs."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import circuit_clock as clock, current

RECEIPT = Path(__file__).with_suffix(".json")
WAITS = 192
WORDS = ("ABB", "BAB", "BBA")
FACE = law.Opportunity("face", 10, 0)


def intervals():
    """Use the exact port frame and outward intervals for all margin checks."""
    turns, _, ready, _ = current.frame()
    iv = ready[0, 0].ctx
    gamma = (3 + iv.sqrt(5)) / 2
    r = np.diag([ready[i, i] / ready[3, 3] for i in range(5)])
    clock.check(current.as_complex(r), clock.matrices()[0])

    # Any native outbound tag, at either displaced single. The combined
    # return tag projector commutes with the link and all work filters.
    projections = {}
    for h, p in ((3, 0), (8, 5)):
        k = turns[p, -1] @ r
        # Tags 0 and 3 have equal populations and separate T,D components.
        q = [abs(k[0, i]) ** 2 + abs(k[3, i]) ** 2 for i in range(5)]
        q[0] = q[3] = (q[0] + q[3]) / 2
        assert all(x > iv.mpf("0.01") for x in q)
        projections[str(h)] = [current.midpoint(x) for x in q]

    a = turns[0, -1] @ r
    b = turns[5, -1] @ r
    # The equal-angle inverse turn on the other end of A acts at 8.
    assert abs((turns[0, 1] @ r)[0, 0]) ** 2 / 2 > iv.mpf("0.25")
    u, v, w = [x[0, :3] for x in (b @ b @ a, b @ a @ b, a @ b @ b)]
    det = abs(
        sum(
            u[i] * (v[j] * w[k] - v[k] * w[j])
            for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
        )
    )
    assert det > iv.mpf("0.0018")  # two largest singular values have product <= 3/2
    # The stable face marker multiplies the ground row by r[0,0].
    assert abs(r[0, 0]) * det / iv.mpf("1.5") > iv.mpf("0.001")
    wait = 1 - iv.exp(-iv.mpf("3.5") / 16)
    ratio = iv.sqrt((1 - iv.exp(-iv.mpf("2.5") / 16)) / wait)
    assert iv.mpf("0.1") < wait < iv.mpf("0.2")
    assert ratio < iv.mpf("0.86")
    assert iv.exp(-gamma / 32) > iv.mpf("0.9")
    assert iv.exp(-iv.mpf(6) / 16) > iv.mpf("0.5")
    assert 1 - iv.exp(-(3 - gamma) / 16) > iv.mpf("0.02")
    # One specified order. Every contact including a return mark or a wait
    # costs at most nine decimal orders of magnitude in probability.
    assert min(0.5**5 * 0.01 / 600, 0.02**3 * 0.5**2 / 240) > 1e-9
    after_release = 1 + 10 + 7 + 4 + 1 + 3 + 1 + WAITS + 6 + 19 + 1 + 2
    assert 5 ** (3 * WAITS) > 10**402

    # Across all histories, including reweighting by the chosen circuit.
    m = iv.mpf("0.9")
    bound = iv.mpf("0.86") ** WAITS * (iv.sqrt(3) * 1000 / m**16 + 2 / m**4 + 2 / m)
    error = iv.mpf("2.5e-9")
    assert bound < error
    # Interval enclosure of the ideal readings on the two arms.
    h, z = iv.exp(-iv.mpf("3.5") / 16), iv.exp(-iv.mpf(3) / 16)
    d = (iv.exp(iv.mpf(1) / 16) - 1) * 6 * (2 - iv.sqrt(3)) / 25
    ideal = {}
    for s, ports in clock.PORTS.items():
        v = np.eye(5, dtype=object)[:, 0]
        for p in ports:
            v = r @ v
            if p is not None:
                v = turns[p, 1] @ v
        v = r @ v
        norm = sum(abs(x) ** 2 for x in v)
        p3 = h * iv.exp(gamma / 16) * sum(abs(x) ** 2 for x in r @ v) / norm
        quiet = z * h * (1 + d * h * p3)
        ideal[s] = (quiet, z * (1 + d * quiet))
    assert ideal["-"][0] - ideal["+"][0] - 2 * error > iv.mpf("9.38e-6")
    assert ideal["-"][1] - ideal["+"][1] - 2 * error > iv.mpf("2.7e-8")
    assert iv.mpf("0.86") ** WAITS * (2 / m**4 + 2 / m) < iv.mpf("1.5e-12")
    quiet_d = z * h * (1 + d * h**2 * iv.exp(gamma / 16))
    return dict(
        projections=projections,
        determinant=current.midpoint(det),
        amplitude_ratio=current.midpoint(ratio),
        waits=WAITS,
        words=list(WORDS),
        error_per_arm=2.5e-9,
        error_doublet=1.5e-12,
        ideal_D=[current.midpoint(x) for x in (quiet_d, z * (1 + d * quiet_d))],
        quiet_lower=9.38e-6,
        private_lower=2.7e-8,
        log10_support_lower=-9 * after_release,
        log10_support_upper=-402,
        ideal={s: [current.midpoint(x) for x in row] for s, row in ideal.items()},
    )


def checkpoint(graph, start):
    """An actual positive release to 3. Continue to the circuit ledger."""
    sim = clock.opening(graph, clock.BASIS[start], listeners=False)
    clock.visit(sim, event(sim, (0, 1), 0), False)
    ledger = sim.snapshot(law.Opportunity("face", 0, 0))
    path = clock.circuit(deepcopy(sim), "+", False)["steps"]
    for i, step in enumerate(path):
        rec, _ = clock.visit(sim, law.Opportunity(*step), False)
        if i == 8:
            assert rec["outcome"] == "released" and step == ["face", 0, 3]
            assert sim.face_homes[10] == (3, 4, 7, 8, 17)
            assert clock.visit(sim, FACE, False)[0]["outcome"] == "stable"
    assert len(path) == 19
    assert sim.snapshot(law.Opportunity("face", 0, 0)) == ledger
    return sim


def pay(sim, i, j):
    op = event(sim, tuple(sorted((i, j))), int(i > j), "reserve")
    assert clock.visit(sim, op, False)[0]["outcome"] == "transferred"


def prepare(sim, word, waits, exact_doublet):
    ledger = [x.copy() for x in (sim.load, sim.electric, sim.reserve2)]
    for i, j in ((0, 4), (4, 3), (3, 8), (8, 17), (1, 2), (2, 3), (3, 8)):
        pay(sim, i, j)
    # Sample paths use a fixed positive tag at each move. The interval
    # calculation allows all outbound tags and both marked return tags.
    for i, j in ((3, 8), (8, 17), (17, 8), (8, 3)):
        op = event(sim, tuple(sorted((i, j))), int(i < j))
        rec, ans = sim.compare(op, Branch([0, 0, 2, 0]))
        assert rec["outcome"] == "odd" and ans[-1]["answer"] == 0
        assert ans[-1]["home"] == i and rec["port"] == (0 if min(i, j) == 3 else 5)
    pay(sim, 3, 2)
    assert all(sim.reserve2[h] == 7 for h in (2, 3, 8, 17))
    for letter in word:
        op = event(sim, (3, 8), 0) if letter == "A" else event(sim, (2, 3), 1)
        rec, _ = clock.visit(sim, op, False)
        assert rec["outcome"] == "odd" and rec["before"] == rec["after"]
        assert rec["port"] == (0 if letter == "A" else 5)
    # This marker prevents the later 2→1 payment from preceding the last A.
    assert (
        clock.visit(sim, law.Opportunity("face", 0, 0), False)[0]["outcome"] == "stable"
    )
    if exact_doublet:
        # Keep the exact zero in this known invariant block. Even a
        # 1e-16 SVD error dominates the doublet after 192 waits.
        assert np.linalg.norm(sim.hands[3, :3]) < 1e-12
        sim.hands[3, :3] = 0
        sim.hands[3] /= np.linalg.norm(sim.hands[3])
    for _ in range(waits):
        rec, _ = sim.compare(FACE, Branch([1, 0, 0, 1, 1]))
        assert rec["outcome"] == "waiting"
    for i, j in ((17, 8), (8, 3), (8, 3), (3, 4), (4, 0), (2, 1)):
        pay(sim, i, j)
    for old, new in zip(ledger, (sim.load, sim.electric, sim.reserve2), strict=True):
        np.testing.assert_array_equal(old, new)


def read(sim, s):
    """Keep all 16 replies even when the incoming listeners are far from ground."""
    clock.circuit(sim, s, False)
    pay(sim, 3, 8)
    mass = quiet = private = 0.0
    for u, v, x, y in product((0, 1), repeat=4):
        trial = deepcopy(sim)
        _, a = trial.compare(event(trial, (3, 8), 0), Branch([u, v]))
        rec, b = trial.compare(event(trial, (8, 17), 1), Branch([x, y]))
        p = 1.0
        for bit, answer in zip((u, v, x, y), a + b, strict=True):
            p *= answer["probabilities"][bit]
        mass += p
        quiet += p * (rec["outcome"] == "quiet")
        private += p * clock.tick(trial, 17)
    clock.check(mass, 1)
    return [float(quiet), float(private)]


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    data = intervals()
    graph = law.graph()
    paths = []
    for start in (1, 4):
        seed = checkpoint(graph, start)
        for word in WORDS if start == 1 else WORDS[:1]:
            for n in (0, WAITS) if word == WORDS[0] else (WAITS,):
                sim = deepcopy(seed)
                exact_doublet = start == 4 and n == WAITS
                prepare(sim, word, n, exact_doublet)
                plus, minus = [read(deepcopy(sim), s) for s in "+-"]
                if start == 4:
                    clock.check(plus, minus)
                    if n == WAITS:
                        assert (
                            max(abs(np.array(plus) - data["ideal_D"]))
                            < data["error_doublet"]
                        )
                elif n == WAITS:
                    for s, p in zip("+-", (plus, minus), strict=True):
                        assert (
                            max(abs(np.array(p) - data["ideal"][s]))
                            < data["error_per_arm"]
                        )
                else:
                    assert abs(plus[0] - data["ideal"]["+"][0]) > 1.0e-4
                paths.append(
                    dict(
                        start=start,
                        order=word,
                        waits=n,
                        exact_doublet=exact_doublet,
                        plus=plus,
                        minus=minus,
                    )
                )
    return dict(**data, paths=paths)


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Repeated circuit comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
