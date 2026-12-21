"""Two-step payments from a phase release, recorded on the relay or listener clock."""

from copy import deepcopy
from itertools import product
import json
from math import pi, exp
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from .quiet_arms import ARMS, FACE, LOAD, PAULI, PAY, apply_one, check, dual, opening
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
SITES = (0, 4, 6)
T = 2 / 165


def calibration(sim):
    """Local comparison after the relay has received a half. All statuses retained."""
    p, _ = sim.readiness_amplitudes(sim.store_levels(0))
    x = exp(-law.BETA / 2) * p[:2] * p[4]
    u, v = x
    assert 0 < u < v < 1 and 1 < u + v
    labels = []
    for j, k in ARMS.items():
        check(float(touch(sim, {k})), 11 / 80)
        check(float(touch(sim, {j})), 11 / 80)
        check(PAY / 600 / float(touch(sim, {k})), T)
        send = event(sim, (k, j), 0, "reserve")
        for t, hand in enumerate(
            (
                np.eye(5)[0],
                np.eye(5)[1],
                np.eye(5)[2],
                (np.eye(5)[0] + 1j * np.eye(5)[2]) / np.sqrt(2),
            )
        ):
            trial = deepcopy(sim)
            trial.reserve2[0] += 1
            _, (ready, _) = trial.readiness_amplitudes(trial.store_levels(k))
            pre = hand / ready
            trial.hands[k] = pre / np.linalg.norm(pre)
            trial.energy2 = trial.total()
            trial.check()
            step, _ = trial.compare(event(trial, (0, k), 0, "reserve"), Branch((0, 0)))
            assert step["outcome"] == "transferred"
            check(trial.hands[k], hand)
            # Sum every number of relay waits before the next ready tick.
            offer, (_, wait) = trial.readiness_amplitudes(trial.store_levels(k))
            check(offer[:2] * p[4], x)
            check(T * p[4] * offer / (1 - abs(wait) ** 2), T * p[4])
            weights = np.array([abs(hand[0]) ** 2, 1 - abs(hand[0]) ** 2])
            mass = hit = retry = 0.0
            for bits in product((0, 1), repeat=2):
                a = deepcopy(trial)
                row, ans = a.compare(send, Branch(bits))
                prob = float(
                    np.prod(
                        [r["probabilities"][b] for r, b in zip(ans, bits, strict=True)]
                    )
                )
                mass += prob
                if row["outcome"] == "transferred":
                    assert bits == (0, 0)
                    assert row["before"]["reserve2"] == [7, 6]
                    assert row["after"]["reserve2"] == [6, 7]
                    hit += prob
                else:
                    assert row["outcome"] == "waiting"
                    assert row["after"]["reserve2"] == [7, 6]
                    row2, ans2 = a.compare(send, Branch((0, 0)))
                    assert row2["outcome"] == "transferred"
                    retry += prob * float(
                        np.prod([r["probabilities"][0] for r in ans2])
                    )
            check(mass, 1)
            check(hit, weights @ x)
            check(retry, weights @ (x * (1 - x)))
            check(((u + v - 1) * hit + retry) / (u * v), 1)
            # A prior wait at a load applies the same diagonal filter at k.
            b = deepcopy(trial)
            row, _ = b.compare(event(b, (0, k), 1), Branch((0, 1)))
            assert row["outcome"] == "waiting" and b.reserve2[k] == 7
            expected = wait * hand
            check(b.hands[k], expected / np.linalg.norm(expected))
            if t < 2:
                labels.append(dict(relay=k, terminal=j, score=t, hit=hit, retry=retry))
        # A paid receiver must answer ready. Reversing the reserve arrow misses.
        reverse = event(sim, (k, j), 1, "reserve")
        row, _ = trial.compare(reverse, Branch((0, 0)))
        assert row["outcome"] == "empty_reserve"
    return x, float(T * p[4]), labels


def blind_kernel(sim, j, rotate=True):
    """Any route to the terminal's first question. Retain one half and three T sites."""
    rate = float(touch(sim, {j}))
    assert rate == 11 / 80
    a = exp(-law.BETA / 2)
    p, (r, w) = sim.readiness_amplitudes(sim.store_levels(0))
    donor = deepcopy(sim)
    donor.reserve2[0] += 1
    paid, (r1, w1) = donor.readiness_amplitudes(donor.store_levels(0))
    check(paid, p * a)
    d = p[4]

    def filter_diag(vec):
        return np.diag(dual(np.diag(vec[:3])))

    hit = filter_diag(r)
    check(filter_diag(r1), hit * a)
    filt = hit + filter_diag(w)
    filt1 = a * hit + filter_diag(w1)
    shape = (20, 9, 9, 9)
    diagonal = np.zeros(shape, complex)
    paused = np.zeros_like(diagonal)
    turns, moves = [], []

    def mask(actors, passive=True):
        out = np.ones(shape, complex)
        for h in actors:
            axis = SITES.index(h)
            local = [1] * 3
            local[axis] = 9
            out *= (filt if passive else hit).reshape(local)
            if passive:
                out[h] *= (filt1 / filt).reshape(local)
        return out

    for face in sim.face_homes:
        if j not in face:
            diagonal += FACE * mask([h for h in face if h in SITES])
        else:
            paused += FACE * mask([h for h in face if h in SITES])
    for i, pair in enumerate(sim.mesh.pair):
        if j in pair:
            paused += (LOAD + 2 * PAY) * mask([h for h in pair if h in SITES])
            continue
        actors = [int(h) for h in pair if h in SITES]
        diagonal += (LOAD + 2 * PAY) * mask(actors)
        gate = mask(actors, False) * d ** (2 - len(actors))
        gate[pair] *= a
        if actors and rotate:
            diagonal -= LOAD * gate
            for sign in (-1, 1):
                ops = []
                for h in actors:
                    angle = sign * (1 if pair[0] == h else -1) * pi / 6
                    turn = law.pulse(int(sim.mesh.port[i]), angle)[:3, :3]
                    ops.append((1 + SITES.index(h), dual(turn)))
                turns.append((LOAD / 2 * gate, ops))
        for h, k in (pair, pair[::-1]):
            moves.append((int(h), int(k), PAY * gate[h]))
            diagonal[h] -= PAY * gate[h]

    def advance(y):
        value = diagonal * y
        for weight, ops in turns:
            z = y
            for axis, matrix in ops:
                z = apply_one(z, axis, matrix)
            value += weight * z
        for h, k, weight in moves:
            value[h] += weight * y[k]
        return value / 600

    identity = np.eye(3).ravel()
    unit = np.broadcast_to(np.einsum("i,j,k->ijk", identity, identity, identity), shape)
    check(advance(unit), (1 - rate) * unit)
    check(paused * unit, rate * 600 * unit)
    k = ARMS[j]
    reward = np.zeros(shape, complex)
    reward[k] = PAY / 600 * a * d * mask([k], False)[k] * unit[k]
    return advance, reward, rate, paused * (1 - d) / 600


def first(advance, reward, rate):
    count = 256
    y = reward.copy()
    for _ in range(count - 1):
        y = reward + advance(y)
    check(y, reward + advance(y), 1e-16)
    # At most one accepting address at the first terminal question.
    assert T * (1 - rate) ** count < 1e-18
    return y


def probe(y):
    effect = y[0, :, 0, 0].reshape(3, 3)[1:, 1:]
    check(effect, effect.conj().T, 1e-16)
    delta = np.trace(PAULI @ effect, axis1=1, axis2=2).real
    return dict(
        baseline=float(np.trace(effect).real / 2), contrast_1e12=(1e12 * delta).tolist()
    )


def blind(sim, j, rotate=True):
    advance, reward, rate, paused = blind_kernel(sim, j, rotate)
    x = first(advance, reward, rate)
    y = first(advance, paused * x, rate)
    return dict(first=probe(x), after_wait=probe(y))


def without_turns(sim, j):
    """Independent 20-location stopped random walk with fixed scores."""
    p, _ = sim.readiness_amplitudes(sim.store_levels(0))
    prop = np.full(20, p[4])
    prop[list(SITES)] = [p[1], p[0], p[0]]
    rate = float(touch(sim, {j}))
    a = exp(-law.BETA / 2)
    matrix = rate * np.eye(20)
    for h, k in sim.mesh.pair:
        if j not in (h, k):
            v = np.eye(20)[h] - np.eye(20)[k]
            matrix += a * prop[h] * prop[k] / 600 * np.outer(v, v)
    k = ARMS[j]
    reward = a * prop[k] * prop[j] / 600 * np.eye(20)[k]
    x = np.linalg.solve(matrix, reward)
    y = np.linalg.solve(matrix, rate * (1 - prop[j]) * x)
    control = blind(sim, j, False)
    for key, z in (("first", x), ("after_wait", y)):
        check(control[key]["baseline"], z[0], 1e-16)
        check(control[key]["contrast_1e12"], 0, 1e-6)
    assert 0 < y[0] < x[0]
    return [float(x[0]), float(y[0])]


def endpoints(sim, launch):
    """Use local answers only. Recover the first directional shift on repeated openings."""
    from . import paid_launch

    table = paid_launch.responses(paid_launch.opening())
    direction = (table[5:7] - table[3:5]).sum(axis=0)
    records = {}
    rows = []
    for j in (7, 15):
        item = blind(sim, j)
        for key in ("first", "after_wait"):
            row = item[key]
            rows.append(row["contrast_1e12"])
            row["contrast_1e12"] = np.round(row["contrast_1e12"], 4).tolist()
        item["no_turns"] = without_turns(sim, j)
        records[str(j)] = item
    inputs = np.array(rows)[[0, 2, 1]]
    # Calibrate on the Pauli axes and leave the delayed receipt of 15 unused.
    w = np.linalg.solve(inputs.T, direction[1:] * 1e12)
    last = np.linalg.solve(inputs.T, rows[3])
    singular = np.linalg.svd(inputs, compute_uv=False)
    assert singular[-1] > 2.4 and singular[0] < 69000
    panel = {}
    for key in ("matched", "held"):
        axis = launch[key]["axis"]
        raw = inputs @ axis
        direct = launch[key]["plus"]["direction"] - launch[key]["minus"]["direction"]
        check(w @ raw * 1e-12, direct, 1e-14)
        check(last @ raw, np.dot(rows[3], axis), 1e-8)
        # Plain first-question difference reverses the sign on the held direction.
        assert direct > 0
        if key == "matched":
            assert 396 < raw[1] - raw[0] < 397
        else:
            assert -16 < raw[1] - raw[0] < -15
        panel[key] = dict(
            input_1e12=np.round(raw, 3).tolist(),
            predicted_15_after_wait_1e12=round(float(last @ raw), 3),
            predicted_direction=float(w @ raw * 1e-12),
        )
    return {
        **records,
        "first_direction_weights": np.round(w, 0).tolist(),
        "last_weights": np.round(last, 6).tolist(),
        "singular_1e12": np.round(singular, 3).tolist(),
        "panel": panel,
    }


def collect(launch):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    sim = opening(law.graph(), homes=SITES)
    x, gain, control = calibration(sim)
    u, v = x
    out = dict(gain=gain, control=control, blind=endpoints(sim, launch))
    for key in ("matched", "held"):
        out[key] = {}
        for sign in ("plus", "minus"):
            item = launch[key][sign]
            rows = {}
            for k in ("4", "6"):
                levels = np.array(item[k])
                assert len(levels) == 2 and min(levels) > 0
                payment = float(sum(levels))
                hit = float(T * (x @ levels))
                retry = float(T**2 * ((x * (1 - x)) @ levels))
                recovered = float(((u + v - 1) * hit / T + retry / T**2) / (u * v))
                check(recovered, payment)
                assert 0 < retry < hit < gain * payment
                rows[k] = dict(
                    payment=payment,
                    first_tick=gain * payment,
                    first_question=hit,
                    retry=retry,
                    reconstructed=recovered,
                )
            check(
                rows["6"]["first_tick"] - rows["4"]["first_tick"],
                gain * item["direction"],
                1e-16,
            )
            out[key][sign] = rows
    return out


def verify(launch):
    result = collect(launch)
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Paid relay receipt changed")
    return result


if __name__ == "__main__":
    from . import paid_launch

    print(json.dumps(verify(paid_launch.verify()), indent=2))
