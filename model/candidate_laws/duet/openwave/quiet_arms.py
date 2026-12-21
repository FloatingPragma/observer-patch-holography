"""Remote readiness on two arms of an all-single Duet opening."""

from copy import deepcopy
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
HOMES = (0, 4, 6, 7, 15)
ARMS = {7: 4, 15: 6}
LOAD, FACE, PAY = np.array(law.OFFER_WEIGHTS) * [20, 50, 10]
assert (LOAD, FACE, PAY) == (13, 12.5, 1)
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def check(x, y, tol=1e-12):
    np.testing.assert_allclose(x, y, rtol=0, atol=tol)


def opening(graph, homes=HOMES):
    sim = law.ExponentialRepair(np.ones(20, int), *graph)
    sim.reserve2.fill(6)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[list(homes)] = np.eye(5)[0]
    sim.hands[0] = np.eye(5)[1]
    sim.energy2 = sim.total()
    sim.check()
    return sim


def dual(k):
    return np.kron(k.conj().T, k.T)


def apply_one(x, axis, matrix):
    y = np.moveaxis(x, axis, 0)
    z = (matrix @ y.reshape(9, -1)).reshape(y.shape)
    return np.moveaxis(z, 0, axis)


def kernel(sim, home, sites, full=False):
    """Backward sum over all histories ending at this listener's next question."""
    n = len(sites)
    p, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(0))
    r, w = np.diag(ready[:3]), np.diag(wait[:3])
    hit = np.diag(dual(r))
    filt = hit + np.diag(dual(w))
    rate = float(600 * touch(sim, {home}))
    assert rate == 82.5
    hazard = 0.0
    diagonal = np.zeros((9,) * n, complex)
    passive = np.zeros_like(diagonal)
    terms = []

    def mask(actors, v):
        out = 1.0
        for h in actors:
            axis = sites.index(h)
            out = out * v.reshape([9 if j == axis else 1 for j in range(n)])
        return out

    for face in sim.face_homes:
        actors = [h for h in face if h in sites]
        if home in face:
            passive += FACE * mask(actors, filt)
        elif actors:
            diagonal += FACE * mask(actors, filt)
            hazard += FACE
    for k, pair in enumerate(sim.mesh.pair):
        actors = [int(h) for h in pair if h in sites]
        if home in pair:
            passive += (LOAD + 2 * PAY) * mask(actors, filt)
            continue
        if not actors:
            continue
        hazard += LOAD + 2 * PAY
        gate = LOAD * (1 if len(actors) == 2 else p[4])
        diagonal += (LOAD + 2 * PAY) * mask(actors, filt) - gate * mask(actors, hit)
        port = int(sim.mesh.port[k])
        for sign in (-1, 1):
            ops = []
            for h in actors:
                angle = (1 if pair[0] == h else -1) * sign * pi / 6
                u = law.pulse(port, angle)
                check(u[:3, 3:], 0)
                ops.append((sites.index(h), dual(u[:3, :3] @ r)))
            terms.append((gate / 2, ops))
    if full:
        diagonal += 600 - hazard - rate
        hazard = 600 - rate

    def advance(effect):
        value = diagonal * effect
        for weight, ops in terms:
            y = effect
            for axis, mat in ops:
                y = apply_one(y, axis, mat)
            value += weight * y
        return value / hazard

    stop = rate / (hazard + rate)

    def before(effect):
        total = np.zeros_like(diagonal)
        tail = 1.0
        while tail > 1e-16:
            total += stop * tail * effect
            tail *= 1 - stop
            effect = advance(effect)
        return total

    one = np.eye(3).ravel()
    unit = mask(sites, one)
    check(advance(unit), unit)
    check(passive * unit, rate * unit)
    relay = ARMS[home]
    ground = mask([h for h in sites if h != relay], one) * mask([relay], np.eye(9)[0])
    return before, passive / rate, ground


def readings(sim, home, full=False, homes=HOMES):
    """Retain every third answer. Compute the full three-bit law too."""
    sites = [h for h in homes if h != home]
    before, passive, ground = kernel(sim, home, sites, full)
    p, (ready, _) = sim.readiness_amplitudes(sim.store_levels(0))
    g, m, _, _, d = p
    r = np.diag(ready[:3])
    meter = np.diag(p[:3])
    rate = float(600 * touch(sim, {home}))
    relay = ARMS[home]
    unit = np.eye(3).ravel()
    for _ in range(len(sites) - 1):
        unit = np.multiply.outer(unit, np.eye(3).ravel())

    # X maps the relay just before question two to its readiness.
    # Pull it through every intervening proposal missing the listener.
    z = before(ground)
    x = m * unit + (g - m) * z
    terms = []
    b = {}
    for i, pair in enumerate(sim.mesh.pair):
        if home not in pair:
            continue
        other = int(sum(pair) - home)
        assert other == relay or other not in sites
        port = int(sim.mesh.port[i])
        weight = LOAD / (2 * rate)
        b[other] = np.zeros((3, 3), complex)
        for sign in (-1, 1):
            u = law.pulse(port, sign * pi / 6)[:3, :3]
            delta = r.conj().T @ (u.conj().T @ meter @ u - meter) @ r
            b[other] += weight * delta
            # Listener ground is insensitive to an axial turn at first contact.
            if port == 1:
                check(delta, 0)
                continue
            terms.append((u[:, 0], other, dual(u.conj().T @ r)))
    # Just after question one, the effect for a ready third answer is
    # local ⊗ I + linked ⊗ x. This keeps the two quiet pulse signs paired.
    linked = b.pop(relay)
    local = meter + d * sum(b.values())
    gain = linked[0, 0].real
    check(gain, LOAD / rate * g * (m - g) * 6 * (2 - np.sqrt(3)) / 25)
    check(local[0, 0], g + d * gain)

    def project(effect):
        # Keep small differences away from the order-one baseline.
        H = effect[(slice(None),) + (0,) * (len(sites) - 1)].reshape(3, 3)[1:, 1:]
        check(H, H.conj().T)
        return np.r_[np.trace(H).real / 2, 1e12 * np.einsum("ij,kji->k", H, PAULI).real]

    constant = np.array([1.0, 0.0, 0.0, 0.0])

    def start(local, linked):
        # Free first question, then average over all offers preceding it.
        y = passive * (linked[0, 0] * x)
        for v, other, gate in terms:
            u = (v.conj() @ local @ v - local[0, 0]) * unit
            u += (v.conj() @ linked @ v - linked[0, 0]) * x
            if other == relay:
                # The both-ready branch replaces the unturned ready filter
                # on the relay too. Even an unchanged listener coefficient
                # can multiply a change in the relay's next readiness.
                axis = sites.index(relay)
                u = apply_one(u, axis, gate) + linked[0, 0] * apply_one(
                    x, axis, gate - dual(r)
                )
            else:
                u *= d
            y += weight * g * u
        return local[0, 0].real * constant + project(before(y))

    second = (g + gain * d) * constant + gain * project(x)
    third = start(local, linked)
    # A wait on the first question leaves the listener in the ground ray.
    # A wait on the second leaves the diagonal effect p(1-p) at that site.
    wait_first = (1 - g) * (
        (g + gain * d) * constant + gain * project(before(passive * x))
    )
    wait_second = (1 - g - m) * second + g * m * constant
    replies = {}
    for prefix, parent, yes in (
        ("WW", (1 - g) ** 2 * constant, g * (1 - g) ** 2 * constant),
        ("WR", (1 - g) * g * constant, wait_first - g * (1 - g) ** 2 * constant),
        (
            "RW",
            (1 - (1 - g) ** 2) * constant - second,
            wait_second - g * (1 - g) ** 2 * constant,
        ),
        (
            "RR",
            second - g * (1 - g) * constant,
            third - wait_first - wait_second + g * (1 - g) ** 2 * constant,
        ),
    ):
        replies[prefix + "R"] = yes
        replies[prefix + "W"] = parent - yes
    for vec in replies.values():
        assert np.linalg.norm(vec[1:]) * 1e-12 < vec[0] < 1
    for index, value in enumerate((g * constant, second, third)):
        check(sum(v for k, v in replies.items() if k[index] == "R"), value)
    check(sum(replies.values()), constant)
    return dict(
        home=home,
        second=second,
        third=third,
        wait_first_and_third=wait_first,
        replies=replies,
    )


def matched(sim):
    """Fixed addresses. Omit, then restore, two signed settings in the source diary."""
    p = sim.readiness_amplitudes(sim.store_levels(0))[0]

    def detector(s):
        # Every sign and every reply on 6--15 contributes to the second bit.
        total = 0.0
        for bit, a, b in product(range(2), repeat=3):
            trial = deepcopy(s)
            step, reads = trial.compare(event(trial, (6, 15), bit), Branch((a, b)))
            assert step["before"] == step["after"]
            weight = reads[0]["probabilities"][a] * reads[1]["probabilities"][b] / 2
            _, last = trial.compare(event(trial, (6, 15), 0, "reserve"), Branch((0, 0)))
            total += weight * last[1]["probabilities"][0]
        tau = 1 - abs(law.pulse(5, pi / 6)[0, 0]) ** 2
        check(total, p[0] + tau * p[0] * (p[1] - p[0]) * (abs(s.hands[6]) ** 2 @ p))
        return total

    arms = []
    for sign in (1, -1):
        rows = []
        for i, k in product(range(2), repeat=2):
            s = deepcopy(sim)
            s.hands[0, 1:3] = np.array([1, sign * 1j]) / np.sqrt(2)
            weight = 0.25
            for bit in (i, k):
                row, answers = s.compare(event(s, (0, 6), bit), Branch((0, 0)))
                assert row["outcome"] == "quiet"
                for a in answers:
                    weight *= a["probabilities"][0]
            # Keep both ready answers at the empty reserve, then sum over all
            # answers with the same addresses as a control on the selection.
            all_bits = 0.0
            for mask in product(range(2), repeat=2):
                t = deepcopy(s)
                row, answers = t.compare(event(t, (0, 6), 0, "reserve"), Branch(mask))
                assert row["before"] == row["after"]
                prob = (
                    weight
                    * answers[0]["probabilities"][mask[0]]
                    * answers[1]["probabilities"][mask[1]]
                )
                result = detector(t)
                all_bits += prob * result
                if mask == (0, 0):
                    mass, fixed = prob, result
            rows.append((mass, fixed, weight, all_bits))
        mass, fixed, weight, all_bits = np.array(rows).T
        arms.append(
            dict(
                acceptance=float(sum(mass)),
                weights=(mass / sum(mass)).tolist(),
                matched=fixed.tolist(),
                pooled=float(mass @ fixed / sum(mass)),
                either=float(sum(all_bits) / sum(weight)),
            )
        )
    plus, minus = arms
    check(plus["matched"], minus["matched"])
    check(plus["either"], minus["either"])
    diff = plus["pooled"] - minus["pooled"]
    assert 1e-7 < diff < 1.1e-7
    return dict(arms=arms, shift=diff)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    sim = opening(law.graph())
    assert sim.mesh.n == 20 and list(HOMES) == [0, 4, 6, 7, 15]
    chain = {
        tuple(map(int, e)): int(sim.mesh.port[i])
        for i, e in enumerate(sim.mesh.pair)
        if set(e) <= set(HOMES)
    }
    assert chain == {(0, 4): 5, (4, 7): 0, (0, 6): 0, (6, 15): 5}
    keys = ("second", "third", "wait_first_and_third")
    rows = [readings(sim, h) for h in ARMS]
    effects = np.array([r[k] for k in keys for r in rows])
    a = effects[:, 1:]
    blind = np.cross(*a[:2])
    blind /= np.linalg.norm(blind)
    differences = a @ blind
    check(differences[:2], 0)
    for r in rows:
        for w in ("WW", "WR", "RW", "RR"):
            check((r["replies"][w + "R"] + r["replies"][w + "W"])[1:] @ blind, 0)
    assert 0.225 < differences[2] < 0.227 and 0.252 < differences[3] < 0.255
    singular = np.linalg.svd(a[:3], compute_uv=False)
    assert singular[2] > 0.055
    # Reinsert every disjoint offer and validate the forecast for a held
    # setting at 15 against the separate, uncompressed calculation.
    check_rows = [readings(sim, h, full=True) for h in ARMS]
    for old, new in zip(rows, check_rows, strict=True):
        for w, v in old["replies"].items():
            check(v[0], new["replies"][w][0])
            check(v[1:], new["replies"][w][1:], 3e-5)
    forecast = np.linalg.solve(a[:3].T, a[3])
    launch = np.array([2.0, -1.0, 3.0]) / np.sqrt(14)
    direct = np.array([r[k][1:] for k in keys[:2] for r in check_rows]) @ launch
    check(
        forecast @ direct[:3],
        direct[3],
        2e-4,
    )

    def save(v):
        return [round(float(v[0]), 13), *v[1:].round(3).tolist()]

    return dict(
        units="means, then opposite Pauli X, Y, Z probability differences times 10^12",
        listeners=[
            dict(
                home=r["home"],
                **{k: save(r[k]) for k in keys},
                replies={w: save(v) for w, v in r["replies"].items()},
            )
            for r in rows
        ],
        blind=blind.round(7).tolist(),
        third_differences=differences[2:4].round(3).tolist(),
        singular_values=singular.round(3).tolist(),
        forecast=forecast.round(3).tolist(),
        independent_direction=direct.round(3).tolist(),
        control=matched(sim),
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Quiet two-arm comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
