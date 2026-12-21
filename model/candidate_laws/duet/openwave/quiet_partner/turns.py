"""One retained sign distinguishes the two senses of a quiet turn."""

from copy import deepcopy
from itertools import product
import json
from math import acos, cos, pi, sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.release import touch
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
E = np.eye(5, dtype=complex)
TAU = pi / 6
UNIT = law.OFFER_WEIGHTS[0] / 60
QUIET = (10, 15)
STOP = (6, 15)


def start(sign, location):
    loads = np.ones(20, int)
    loads[0] += sign
    loads[[1, 4, 15, location]] -= sign
    sim = law.ExponentialRepair(loads, *law.graph())
    sim.reserve2[:] = 6
    sim.reserve2[[0, 6]] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = E[4]
    sim.hands[0] = E[0]
    return sim


def path(initial, sign, word, cut=0):
    """One positive history. Put cut of the quiet contacts before the launch."""
    sim = deepcopy(initial)
    for j in range(len(word) + 1):
        if j == cut:
            rec, _ = sim.compare(
                event(sim, (0, 6), int(sign < 0)), Branch((0, 0, 2, 4))
            )
            assert rec["outcome"] == "odd" and np.all(sim.reserve2 == 6)
        if j < len(word):
            rec, _ = sim.compare(event(sim, QUIET, int(word[j] == "+")), Branch((0, 0)))
            assert rec["before"] == rec["after"]
            if sim.initial[10] == sim.initial[15]:
                assert rec["outcome"] == "quiet" and rec["port"] == 1
            else:
                assert rec["outcome"] == "insufficient_reserve"
    sim.check()
    return sim


def terminal(sim):
    """Tag rates at 6 given joint approval at either strict setting."""
    answer = np.zeros((2, 5))
    for t, work in product((0, 1), range(3)):
        # Triplet times upper stays a product. Any positive other work
        # outcome gives the same marginal at 6.
        rec, logs = deepcopy(sim).compare(event(sim, STOP, t), Branch((0, 0, work, 2)))
        assert rec["outcome"] == "strict" and rec["port"] == 5
        assert logs[4]["home"] == 6
        answer[t] += logs[2]["probabilities"][work] * np.array(logs[4]["probabilities"])
    np.testing.assert_allclose(answer[:, 0], answer[:, 3], rtol=0, atol=1e-12)
    assert abs(answer[:, 1:3]).max() < 1e-13
    np.testing.assert_allclose(answer.sum(axis=1), 1, rtol=0, atol=1e-12)
    return answer[:, 4]


def full(sim):
    """Include every work and phase answer at both sites of the terminal contact."""
    incoming = np.kron(*sim.hands[list(STOP)])
    data = np.zeros((2, 3, 3, 5, 5))
    for t in (0, 1):
        branches, rec = pair_branches(sim, event(sim, STOP, t))
        assert rec["outcome"] == "strict"
        for key, op in branches.items():
            if key[:2] == (0, 0):
                data[(t, *key[2:])] = np.linalg.norm(op @ incoming) ** 2
    return data


def geometry():
    # Rotation of the axial doublet followed by the port-5 turn.
    g = (1 - sqrt(5)) / 2
    r = sqrt(1 + g * g)
    c = cos(TAU) + (1 - cos(TAU)) / r**2
    offset = -(1 - cos(TAU)) * g * g / r**3
    return np.array([[c, offset + t / (2 * sqrt(5))] for t in (-1, 1)])


def word(net, length):
    assert abs(net) <= length and (length - net) % 2 == 0
    return "+" * ((length + net) // 2) + "-" * ((length - net) // 2)


def read(labels):
    """Learn both quadratures using no-change, plus and minus labels only."""
    z = 2 * labels - 1
    c = float(np.mean((z[1] + z[-1]) / (2 * z[0])))
    step = acos(c)
    response = np.column_stack([z[0], (z[1] - z[-1]) / (2 * np.sin(step))])
    assert np.linalg.svd(response, compute_uv=False)[-1] > 0.31
    angles = np.arange(len(z)) * step
    expected = np.array([np.cos(angles), np.sin(angles)])
    reconstructed = np.linalg.solve(response, z.T)
    np.testing.assert_allclose(reconstructed, expected, rtol=0, atol=1e-11)
    np.testing.assert_allclose(response, geometry(), rtol=0, atol=1e-12)
    return step, response


def replay(sign):
    near = start(sign, 10)
    far = start(sign, 12)
    # Use the shortest representative of each residue.
    labels = np.array(
        [terminal(path(near, sign, word(m, abs(m)))) for m in range(-6, 6)]
    )
    labels = np.roll(labels, -6, axis=0)
    step, response = read(labels)
    gaps = np.array([abs(labels[i] - labels[j]) for i in range(12) for j in range(i)])
    assert np.min(gaps[:, 1]) > 0.016 and np.linalg.norm(gaps, axis=1).min() > 0.112
    np.testing.assert_allclose(
        terminal(path(near, sign, "+" * 12)), labels[0], atol=1e-12, rtol=0
    )
    # Move turns across the launch and reverse their order.
    for w in ("+", "-", "++-", "+-+", "-++", "++++++"):
        outcome = labels[w.count("+") - w.count("-")]
        for cut in (0, len(w)):
            np.testing.assert_allclose(
                terminal(path(near, sign, w, cut)), outcome, atol=1e-12, rtol=0
            )
            np.testing.assert_allclose(
                terminal(path(far, sign, w, cut)), labels[0], atol=1e-12, rtol=0
            )

    # Any two matched words have equal prior weights. Disjoint conditional
    # mixtures over the same eight approval slots, all terminal tags retained.
    panels = {m: full(path(near, sign, word(m, 8))) for m in (0, 6, 2, 8)}
    np.testing.assert_allclose(
        panels[0] + panels[6], panels[2] + panels[8], atol=1e-12, rtol=0
    )
    np.testing.assert_allclose(
        full(path(near, sign, "+-")), full(path(near, sign, "-+")), atol=1e-12, rtol=0
    )
    # One fair turn. All work and phase labels versus the binary tag test.
    plus, minus = [full(path(near, sign, w)) for w in ("+", "-")]
    correct = np.maximum(plus, minus).sum() / (plus + minus).sum()
    witness = (labels[1, 1] - labels[1, 0] - labels[-1, 1] + labels[-1, 0]) / 4
    assert abs(witness - 1 / (8 * sqrt(5))) < 1e-12
    assert abs(correct - 0.5 - witness) < 1e-12
    # A contrasting intervention, complete erasure in the native 3/4 basis.
    erased = []
    for w in ("+", "-"):
        sim = path(near, sign, w)
        q = abs(sim.hands[15]) ** 2
        total = np.zeros(2)
        for i in (3, 4):
            sim.hands[15] = E[i]
            total += q[i] * terminal(sim)
        erased.append(total)
    np.testing.assert_allclose(erased[0], erased[1], rtol=0, atol=1e-12)

    return dict(
        step=step,
        response=response.tolist(),
        tag4=labels.tolist(),
        erased=erased[0].tolist(),
        best_success=float(correct),
        one_bit=float(witness),
        minimum=gaps.min(axis=0).tolist(),
        joint_gap=float(np.linalg.norm(gaps, axis=1).min()),
    )


def active_rates(initial):
    ready = [
        initial.readiness_amplitudes(initial.store_levels(i))[0][0 if i == 0 else 4]
        for i in range(20)
    ]
    hazard = veto = 0.0
    for kind, size, bits, mass in zip(
        ("load", "face", "reserve"),
        (30, 12, 30),
        (2, 5, 2),
        law.OFFER_WEIGHTS,
        strict=True,
    ):
        for i, b in product(range(size), range(bits)):
            op = law.Opportunity(kind, i, b)
            actors = initial.actors(op)
            if {0, 6}.intersection(actors):
                approval = np.prod([ready[k] for k in actors])
                hazard += mass / (size * bits) * approval
                if kind == "face" and i == 4:
                    veto += mass / (size * bits) * (1 - approval)
            else:
                rec = deepcopy(initial).apply(op)
                assert rec["before"] == rec["after"]
    return hazard, 2 * UNIT * ready[10] * ready[15], veto


def free(sign, calibration):
    """Predict the freely selected one-bit correlation by the local question count."""
    initial = start(sign, 10)
    a, h, veto = active_rates(initial)
    sim = path(initial, sign, "")
    touch6 = float(touch(sim, {6}))
    c = cos(calibration["step"])
    x = calibration["one_bit"]

    def generating(n, z):
        return a / (a + h * (1 - z)) * (touch6 / (touch6 + h * (1 - z))) ** n

    # Fair unobserved turns and complete dephasing after each quiet turn
    # give the same terminal marginal through every number of approved turns.
    c0 = calibration["response"][0][0]
    z = np.diag([-1.0, 1.0])
    pulses = [law.pulse(1, t * TAU)[3:, 3:] for t in (-1, 1)]
    images = np.array([q @ z @ q.conj().T for q in pulses])
    np.testing.assert_allclose(images.mean(axis=0), c * z, atol=1e-12, rtol=0)
    for m in images:
        np.testing.assert_allclose(np.diag(np.diag(m)), c * z, atol=1e-12, rtol=0)
    # Cross-check small lengths by direct fair-word enumeration.
    table = np.array(calibration["tag4"])
    for k in range(1, 9):
        exact = low = marginal = 0.0
        for signs in product((-1, 1), repeat=k):
            tags = table[sum(signs) % 12]
            exact += signs[0] * (tags[1] - tags[0]) / 2 ** (k + 1)
            low += signs[0] * ((1 - tags[0]) - (1 - tags[1])) / 2 ** (k + 1)
            marginal += tags.mean() / 2**k
        assert abs(exact - x * c ** (k - 1)) < 1e-12
        assert abs(low - exact) < 1e-12 and abs(2 * marginal - 1 - c0 * c**k) < 1e-12

    rows = {}
    for n in (1, 2, 4, 8, 16):
        moment = generating(n, c)
        blank = generating(n, 0)
        rows[str(n)] = dict(
            no_quiet=float(blank),
            tag4=float((1 + calibration["response"][0][0] * moment) / 2),
            signed=float(x * (moment - blank) / c),
        )
    # For n=1, denominator all tagged launches, including misses.
    p, _ = sim.readiness_amplitudes(sim.store_levels(6))
    hit = 2 * UNIT / touch6 * p[4] * (p @ abs(sim.hands[6]) ** 2)

    # A veto on face 4 removes even its earlier refusals. At n=1 a strict
    # terminal already excludes any face-4 contacts since launch.
    def first(rate):
        b = rate / (rate + h) * touch6 / (touch6 + h)
        z = rate / (rate + h * (1 - c)) * touch6 / (touch6 + h * (1 - c))
        kept = hit * a / rate
        signed = kept * x * (z - b) / c
        positive = kept * (1 + c0 * z - b * (1 + c0)) / 2
        negative = kept * (1 - c0 * z - b * (1 - c0)) / 2
        assert abs(positive + negative - kept * (1 - b)) < 1e-12
        assert signed**2 < negative < positive
        return dict(
            strict=float(kept),
            signed=float(signed),
            tag4_second=float(positive),
            other_second=float(negative),
        )

    all_starts = first(a)
    assert abs(all_starts["signed"] - hit * rows["1"]["signed"]) < 1e-12
    return dict(
        launch_hazard=float(a),
        quiet=float(h),
        touch6=touch6,
        conditional=rows,
        first=all_starts,
        without_face4=first(a + veto),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    data = replay(1)
    assert same(replay(-1), data)
    exposure = free(1, data)
    assert same(free(-1, data), exposure)
    return dict(turns=data, forecast=exposure)


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["forecast"]["first"])
