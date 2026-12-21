"""How much can a future record add to the history of a single moving sign?"""

from hashlib import sha256
from itertools import product
from math import ceil, exp, log, pi, sqrt
from pathlib import Path
import gzip
import json

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, opening, pair_branches
from ..receipts import same
from .release import touch
from .row_04 import mobile

RECEIPT = Path(__file__).with_suffix(".json")
TAU = 6 * (2 - sqrt(3)) / 25
C = 1 - exp(-law.BETA)
GAP = 1 - sqrt(1 - TAU)
LOSS = C**2 * GAP**2 / 32
E = np.eye(5, dtype=complex)


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)


def movement(graph, j, sign):
    """First question at either end is a handoff. Sum all work and phase tags."""
    sim = opening(graph, pair=(0, j), loads=(1 + sign, 1))
    op = event(sim, (0, j), int(sign < 0))
    branches, row = pair_branches(sim, op)
    assert row["outcome"] == "odd" and row["after"]["load"] == [1, 1 + sign]
    assert row["after"]["reserve2"] == [37, 37]
    selected = law.OFFER_WEIGHTS[0] / 60 / float(touch(sim, {0, j}))
    check(selected, 13 / 250)
    match = exp((1 + law.GAMMA - 38) * law.BETA)
    prob = np.exp((np.array(law.SCORES) - 18.5) * law.BETA)
    effect = np.tile(prob, 5)
    values = []
    # Two circular rays in the score-one plane. Orient by the axial projector.
    for axis in (law.ports.OPPOSITE[1], 1):
        ray = law.FRAME.conj().T @ law.ports.P[axis] @ law.FRAME @ E[1]
        ray /= np.linalg.norm(ray)
        check(abs(ray) ** 2, [0, 0.5, 0.5, 0, 0])
        psi = np.kron(ray, E[4])
        total = result = 0.0
        for key, k in branches.items():
            if key[:2] == (0, 0):
                weights = abs(k @ psi) ** 2
                total += weights.sum()
                result += effect @ weights
        check(total, match)
        values.append(float(result / total))
        trial = opening(graph, pair=(0, j), loads=(1 + sign, 1))
        trial.hands[:] = E[4]
        trial.hands[0] = ray
        trial.compare(op, Branch((0, 0)))
        _, reads = trial.compare(event(trial, (0, j), 0, "reserve"), Branch((1, 0)))
        check(reads[1]["probabilities"][0], values[-1])
    contrast = values[0] - values[1]
    check(contrast, 0 if j == 1 else TAU * sqrt(5) / 3 * (prob[1] - prob[0]))
    return dict(
        sign=sign,
        receiver=j,
        joint_prefix=selected * match,
        positive=values[0],
        negative=values[1],
        contrast=contrast,
        per_opening=selected * match * contrast,
    )


def area(pair):
    """Norm of the exterior product of the two unnormalized output columns."""
    return sqrt(max(0.0, float(np.linalg.det(pair.conj().T @ pair).real)))


def local_check(graph):
    """Check the area sum on complete instruments, including refusals and waits."""
    tested = 0
    peer = np.array([1, 1j, 1, 1j, 1]) / sqrt(5)
    planes = [E[1:3].T, E[:2].T, np.stack([(E[0] + 1j * E[2]) / sqrt(2), E[1]], axis=1)]
    for j, bit, q2 in product((1, 4, 6), (0, 1), (6, 38)):
        sim = opening(graph, pair=(0, j), loads=(2, 1), reserves=(q2, q2))
        op = event(sim, (0, j), bit)
        ks, _ = pair_branches(sim, op)
        u = law.pulse(int(sim.mesh.port[op.index]), (2 * bit - 1) * pi / 6)
        check(np.linalg.norm(u[1:3, 0]) ** 2, 0 if j == 1 else TAU)
        probs, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(0))
        for plane in planes:
            w = float(np.linalg.norm(plane[0]) ** 2)
            x = np.kron(plane, peer[:, None])
            sums = np.zeros(2)
            for key, k in ks.items():
                sums[key[0]] += area(k @ x)
            p = probs[1]
            q = p * (1 - C * w)
            check(sums, [sqrt(p * q), sqrt((1 - p) * (1 - q))])
            factor = (p + q) / (2 * sqrt(p * q))
            assert sums @ [factor, 1] <= 1 + 1e-12
            assert log(factor) >= C**2 * w**2 / 8 - 1e-12
            yes = np.linalg.qr(ready[:, None] * plane)[0]
            no = np.linalg.qr(wait[:, None] * plane)[0]
            assert np.linalg.norm(yes[0]) ** 2 <= w + 1e-12
            assert np.linalg.norm(no[0]) ** 2 >= w - 1e-12
            if j != 1 and q2 == 38:
                assert w + np.linalg.norm((u @ yes)[0]) ** 2 >= GAP - 1e-12
            tested += 1
    return tested


def forecast(graph):
    """Compare two predictions on the existing T record, including every wait."""
    raw = gzip.decompress(mobile.ARCHIVE.read_bytes())
    digest = sha256(raw).hexdigest()
    assert digest == json.loads(mobile.RECEIPT.read_text())["archive_sha256"]
    sim = mobile.opening(graph, "T")
    holder = ticks = turns = moves = questions = 0
    k = np.eye(3, dtype=complex)
    gain = 0.0
    differences = []
    for kind, addr, bit, mask, *_ in json.loads(raw)["T"]:
        op = law.Opportunity(mobile.KINDS[kind], addr, bit)
        actors = sim.actors(op)
        if holder in actors:
            questions += 1
            answer = (mask >> actors.index(holder)) & 1
            ticks += answer
            p, (yes, no) = sim.readiness_amplitudes(sim.store_levels(holder))
            weights = abs(k) ** 2
            informed = p[:3] @ weights[:, 0] / weights[:, 0].sum()
            blind = p[:3] @ weights.sum(axis=1) / weights.sum()
            differences.append(float(abs(informed - blind)))
            gain += log(informed / blind if answer else (1 - informed) / (1 - blind))
            k = (yes if answer else no)[:3, None] * k
            k /= np.linalg.norm(k)
        if mask != (1 << len(actors)) - 1:
            continue
        row = sim.apply(op)
        if holder in actors and kind == 0 and row["outcome"] != "insufficient_reserve":
            port = int(sim.mesh.port[addr])
            angle = (2 * bit - 1) * pi / 6
            k = law.pulse(port, angle if actors[0] == holder else -angle)[:3, :3] @ k
            turns += int(port != 1)
            if sim.load[holder] != 2:
                holder = actors[1 - actors.index(holder)]
                moves += 1
    check(gain, log(3 * np.linalg.norm(k[:, 0]) ** 2 / np.linalg.norm(k) ** 2))
    assert moves == 89
    return dict(
        archive_sha256=digest,
        questions=questions,
        ready=ticks,
        nonaxial=turns,
        moves=moves,
        max_ready_difference=max(differences),
        mean_ready_difference=float(np.mean(differences)),
        informed_minus_blind=gain,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    assert set(graph[0].port) == {0, 1, 5}
    n = ceil(log(1000) / LOSS)
    assert exp(-n * LOSS) <= 0.001 < exp(-(n - 1) * LOSS)
    return dict(
        mixing=TAU,
        turn_loss=LOSS,
        turns_for_one_in_a_thousand=n,
        instrument_cases=local_check(graph),
        movement=[movement(graph, j, s) for j, s in product((6, 4, 1), (1, -1))],
        forecast=forecast(graph),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Triplet prediction changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
