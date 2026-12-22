"""Six axial round trips and a stationary sign, with all readiness replies."""

from copy import deepcopy
from itertools import product
import json
from math import exp, log10, pi
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.openwave.loop import move
from model.candidate_laws.duet.quantum.instrument import event, pair_branches

RECEIPT = Path(__file__).with_suffix(".json")
BASIS = np.eye(5, dtype=complex)
GAMMA = (3 + 5**0.5) / 2
SCORES = np.array([0, 1, 1, GAMMA, GAMMA])
PRICES = (4, 4, 3.5, 3.5)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)


def pure(v):
    return np.outer(v, v.conj())


def opening(sign, control):
    load = np.ones(20, int)
    load[0] += sign
    load[4] -= sign
    s = law.ExponentialRepair(load, *apparatus()[0])
    s.hands[:] = BASIS[4]
    s.hands[0] = (BASIS[0] + BASIS[3]) / 2**0.5 if control else BASIS[0]
    s.reserve2.fill(6)
    s.reserve2[[0, 1, 6]] = 8
    s.energy2 = s.total()
    s.check()
    return s


def programme(s, sign, control, trip):
    if not control:
        yield move(s, 6, 0, sign)  # Common oblique hold on the sharp input.
    high = move(s, 1, 0, sign)
    low = move(s, 0, 1, sign)

    def pay(a, b):
        return event(s, sorted((a, b)), int(a > b), "reserve")

    for _ in range(6):
        if trip:
            yield from (high, low, low, high)
        else:
            yield from (
                high,
                pay(0, 6),
                pay(1, 5),
                high,
                pay(1, 0),
                pay(5, 1),
                pay(6, 15),
                pay(15, 5),
                pay(5, 1),
            )


def settle(s):
    assert np.all(s.load == 1)
    assert np.max(abs(s.cycles.T @ s.electric)) == 1
    s.check()
    _, adj, bound = apparatus()
    assert law.sphere._consent(s.load, np.array(adj).T, bound) == 0
    seen = [1 << i for i in range(20)]
    for _ in range(bound):
        seen = [
            u | seen[a] | seen[b] | seen[c]
            for u, (a, b, c) in zip(seen, adj, strict=True)
        ]
    assert bound == 5 and set(seen) == {(1 << 20) - 1}


def repeated(s, op, hands, terminal=False):
    """Complete instrument with an arbitrary word of three possible joint failures."""
    a, b = s.actors(op)
    ops, expected = pair_branches(s, op)
    wait = np.zeros((25, 25), complex)
    for key, k in ops.items():
        if key[:2] != (0, 0):
            close(k, np.diag(np.diag(k)))
            wait += pure(np.diag(k))
    assert abs(wait).max() < 1
    all_retries = np.kron(hands[a], hands[b]) / (1 - wait)
    out = np.zeros_like(all_retries)
    tags = np.zeros(5)
    for key, k in ops.items():
        if key[:2] == (0, 0):
            part = k @ all_retries @ k.conj().T
            out += part
            if len(key) > 2:
                tags[key[-1]] += float(part.trace().real)
    assert s.apply(op) == expected
    close(out.trace(), 1)
    out /= out.trace()  # Avoid repeatedly multiplying roundoff in product marginals.
    if terminal:
        assert expected["outcome"] == "strict" and b == 4
        return tags
    if expected["outcome"] == "odd":
        if expected["before"]["load"] != expected["after"]["load"]:
            close(tags, BASIS[4])
    else:
        assert expected["outcome"] == "transferred"
    blocks = out.reshape(5, 5, 5, 5)
    hands[a] = np.trace(blocks, axis1=1, axis2=3)
    hands[b] = np.trace(blocks, axis1=0, axis2=2)
    close(out, np.kron(hands[a], hands[b]))


def native(sign, control, trip):
    s = opening(sign, control)
    start = s.reserve2.copy()
    hands = [pure(v) for v in s.hands]
    prices = []
    moves = 0
    # One particular untouched global proposal order under free service.
    # Sum all lengths of the repeated requested offers until joint approval.
    weights = np.abs(s.hands[0]) ** 2
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.1)
    for op in programme(s, sign, control, trip):
        home = int(np.flatnonzero(s.load == 1 + sign)[0])
        joint = 1.0
        for i in s.actors(op):
            g = SCORES if i == home else GAMMA
            joint *= np.exp((g - s.reserve2[i] / 2) / 16)
        w = (13 if op.kind == "load" else 2) / 1200
        weights *= w * joint / (1 - w * (1 - joint))
        if home in s.actors(op):
            qa, qb = s.reserve2[list(s.actors(op))] / 2
            assert qa == qb and (
                hands[sum(s.actors(op)) - home][:3, :3].trace().real < 1e-12
            )
            prices.append(float(qa))
        assert max(s.reserve2) <= 9
        repeated(s, op, hands)
        if op.kind == "load" and 6 in s.actors(op):
            # A sharp ground hand until its single common oblique hold.
            weights = weights.sum() * np.diag(hands[0]).real
        moves += int(s.load[home] == 1)
    assert moves == 12 * int(trip)
    assert prices == ([] if control else [4.0]) + list(PRICES) * 6
    assert np.array_equal(s.load, s.initial)
    assert np.array_equal(s.reserve2, start) and not np.any(s.electric)
    tags = []
    for j in (0, 1):
        stop = deepcopy(s)
        tags.append(repeated(stop, event(stop, [0, 4], j), hands, True))
        settle(stop)
    joint = np.exp((SCORES + GAMMA - 7) / 16)
    w = 13 / 1200
    support = float(weights @ (w * joint / (1 - w * (1 - joint))))
    assert 0 < support < 1
    return np.array(hands), np.array(tags), support


def kernel(q, peer):
    """Scalar reduction derived only from scores and the two initial prices."""
    a = np.exp((-0.5 + 1j) * (q - SCORES) / 16)
    b = np.sqrt(1 - abs(a) ** 2)
    r = exp((GAMMA - peer) / 16)
    return r * pure(a) / (1 - pure(b) - (1 - r) * pure(a))


def setup(sign, control):
    s = opening(sign, control)
    hold = move(s, 6, 0, sign)
    axial = move(s, 1, 0, sign)
    assert s.mesh.port[axial.index] == 1
    u = law.pulse(1, sign * pi / 6)
    close(np.linalg.matrix_power(u, 12), BASIS)
    close(u @ np.diag(SCORES), np.diag(SCORES) @ u)
    initial = s.hands[0]
    if not control:
        initial = law.pulse(int(s.mesh.port[hold.index]), sign * pi / 6) @ initial
        assert 0 < abs(initial[0]) ** 2 < 1
    return pure(initial) * kernel(4, 4) ** 12 * kernel(3.5, 3.5) ** 12


def predict(rho, control, angle):
    """Two-setting receiver at 4 after the final strict operation."""
    phases = np.ones(5, dtype=complex)
    phases[3:5] *= -1  # The partner is upper.
    if control:
        phases[3:5] *= np.exp(-1j * angle)
    else:
        phases[1:3] *= np.exp(-1j * angle)
    tau = rho * pure(phases) * kernel(4, 3)
    tags = []
    # Sum the work answers. Only terms within a score sector escape damping.
    damping = np.where(SCORES[:, None] == SCORES[None, :], 1.0, (2 * 22**0.5 + 2) / 15)
    for j in (0, 1):
        u = law.pulse(5, (2 * j - 1) * pi / 6)
        final = damping * (u @ tau @ u.conj().T)
        tags.append(np.real(np.diag(law.basis(4).conj().T @ final @ law.basis(4))))
    return np.array(tags)


def contrast(tags, control):
    return tags[:, 0] + (-1 if control else 1) * tags[:, 3]


def detector(rho, control):
    x, y, z = [
        contrast(predict(rho, control, angle), control) for angle in (0, pi, pi / 2)
    ]
    mean = (x + y) / 2
    coeff = np.column_stack(((x - y) / 2, z - mean))
    return mean, coeff


class Replies:
    """Share uniforms for the two readiness answers in carrier-first order."""

    def __init__(self, uniforms, rng):
        self.uniforms = list(uniforms)
        self.rng = rng

    def choice(self, n, p):
        if self.uniforms:
            assert n == 2
            return int(self.uniforms.pop(0) >= p[0])
        return self.rng.choice(n, p=p)


def trajectory(sign, control, trip, j):
    """One sample for each setting, with every native reply, including waits."""
    seed = [20261222, 1052, sign + 1, int(control), j]
    shared = np.random.default_rng(seed)
    other = np.random.default_rng(seed + [1 + int(trip)])
    s = opening(sign, control)
    records = []
    paired = []
    for op in [*programme(s, sign, control, trip), event(s, [0, 4], j)]:
        actors = s.actors(op)
        home = int(np.flatnonzero(s.load == 1 + sign)[0])
        attempts = []
        while True:
            uniforms = shared.random(2) if home in actors else ()
            if home == actors[1]:
                uniforms = uniforms[::-1]
            row, answers = s.compare(op, Replies(uniforms, other))
            bits = "".join("R" if x["answer"] == "ready" else "W" for x in answers[:2])
            if home in actors:
                paired.append(bits if home == actors[0] else bits[::-1])
            attempts.append(bits + "".join(str(x["answer"]) for x in answers[2:]))
            if row["outcome"] != "waiting":
                assert row["outcome"] in ("transferred", "odd", "strict")
                if row["outcome"] == "odd" and len(answers) > 2:
                    assert answers[-1]["answer"] == 4
                break
        records.append([op.kind, op.index, op.choice, attempts])
    settle(s)
    return records, paired


def verify(write=False):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    output = []
    for sign, control in product((1, -1), (False, True)):
        rho = setup(sign, control)
        mean, coeff = detector(rho, control)
        det = float(np.linalg.det(coeff))
        assert abs(det) > (0.125 if control else 0.000796)
        if not control:
            shifted = predict(rho, control, 1 / 16)
            baseline_tags = predict(rho, control, 0)
            assert max(abs(contrast(shifted - baseline_tags, control))) > 0.00147
        baseline = None
        responses = {}
        for trip in (False, True):
            hands, tags, support = native(sign, control, trip)
            if not trip:
                baseline = hands
            close(hands[1:], baseline[1:])
            angle = sign * 5 / 3 if control and trip else 0
            link = np.ones(5, dtype=complex)
            link[3:] = np.exp(-1j * angle)
            close(hands[0], rho * pure(link))
            close(tags, predict(rho, control, angle))
            x = np.linalg.solve(coeff, contrast(tags, control) - mean)
            np.testing.assert_allclose(
                x, (np.cos(angle), np.sin(angle)), rtol=0, atol=1e-10
            )
            examples = []
            for j in (0, 1):
                witness, bits = trajectory(sign, control, trip, j)
                if not trip:
                    responses[j] = bits
                assert bits == responses[j]
                examples.append(witness)
            output.append(
                dict(
                    sign=sign,
                    control=control,
                    trip=trip,
                    det=det,
                    angle=float(np.arctan2(x[1], x[0])),
                    tags=tags.tolist(),
                    log10_free=log10(support),
                    trials=examples,
                )
            )
    if write and not RECEIPT.exists():
        with RECEIPT.open("x") as f:
            for_data = [json.dumps(r, separators=(",", ":")) for r in output]
            print("[\n" + ",\n".join(for_data) + "\n]", file=f)
    expected = json.loads(RECEIPT.read_text())
    assert len(expected) == len(output) == 8
    for past, fresh in zip(expected, output, strict=True):
        for key in ("tags", "angle", "det", "log10_free"):
            np.testing.assert_allclose(past[key], fresh[key], rtol=0, atol=1e-10)
        for key in ("sign", "control", "trip", "trials"):
            assert fresh[key] == past[key]
    return [{key: value for key, value in r.items() if key != "trials"} for r in output]


if __name__ == "__main__":
    for row in verify(sys.argv[1:] == ["--record"]):
        print(
            row["sign"],
            row["control"],
            row["trip"],
            row["angle"],
            row["log10_free"],
            [t[0] for t in row["tags"]],
        )
