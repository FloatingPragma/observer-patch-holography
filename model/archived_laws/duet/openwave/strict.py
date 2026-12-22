"""Native interference and signed load accounting at a strict repair."""

from copy import deepcopy
from itertools import product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event, opening, pair_branches
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
IDENTITY = np.eye(5, dtype=complex)
X = np.array([1, 0, 0, -1, 0])
Z = np.array([1, 0, 0, 1, -1])


def prepare(graph, loads, bit, x_home):
    law = opening(graph, loads=loads, reserves=(6, 6))
    law.reserve2[:] = 6
    law.hands[:] = IDENTITY[:, 4]
    law.energy2 = law.total()
    op = event(law, (0, 1), bit)
    port = int(law.mesh.port[op.index])
    assert port == 1
    turn = duet.pulse(port, (2 * bit - 1) * pi / 6)
    targets = [(IDENTITY[:, 0] + IDENTITY[:, 4]) / sqrt(2) for _ in range(2)]
    if x_home is None:
        targets = [duet.basis(home)[:, 0] for home in range(2)]
    else:
        targets[x_home] = duet.basis(x_home)[:, 0]
    for home, inverse in enumerate((turn.conj().T, turn)):
        _, (ready, _) = law.readiness_amplitudes(law.store_levels(home))
        ray = (inverse @ targets[1 - home]) / ready
        law.hands[home] = ray / np.linalg.norm(ray)
    return law, op


def distribution(branches, vectors):
    table = np.zeros((3, 3, 5, 5))
    for key, k in branches.items():
        if key[:2] == (0, 0):
            table[key[2:]] = sum(float(np.linalg.norm(k @ v) ** 2) for v in vectors)
    return table


def direct(law, op, calculated):
    """Check all detectable work/first-phase branches with compare()."""
    joint = np.zeros_like(calculated)
    used = 0
    post = None
    for a, b, j in product(range(3), range(3), range(5)):
        if calculated[a, b, j].sum() < 1e-16:
            continue
        active = deepcopy(law)
        draw = Branch((0, 0, a, b, j))
        row, replies = active.compare(op, draw)
        assert row["outcome"] == "strict"
        assert all(read["analyser"] == "native" for read in replies[-2:])
        p = np.prod([r["probabilities"][k] for r, k in zip(replies[:5], draw.indices[:5], strict=True)])
        joint[a, b, j] = p * np.array(replies[-1]["probabilities"])
        used += 1
        if post is None:
            post = active
    np.testing.assert_allclose(joint, calculated, rtol=0, atol=1e-12)
    return joint, used, post


def summarize(table, x_home):
    d = table.sum(axis=(0, 1))
    d /= d.sum()
    if x_home == 1:
        d = d.T
    # On the Z receiver, 0 and 3 jointly report its lower ray;
    # 4 reports the independently tagged upper ray.
    conditional = [
        float(X @ d[:, [0, 3]].sum(axis=1) / d[:, [0, 3]].sum()),
        float(X @ d[:, 4] / d[:, 4].sum()),
    ]
    return dict(phase_joint=d.tolist(), x_given_lower_or_upper=conditional, xz=float(X @ d @ Z))


def reserve_followup(law):
    """A reachable outgoing work receipt, after the two strict receiver reads."""
    assert np.all(law.load == 1)
    assert abs(law.electric).sum() == 1
    assert np.all(2 * abs(law.cycles.T @ law.electric) <= np.sum(law.cycles**2, axis=0))
    move = event(law, (0, 6), 0, "reserve")
    hands = law.hands.copy()
    ready = [law.readiness_amplitudes(law.store_levels(h))[1][0] for h in (0, 6)]
    row, reads = law.compare(move, Branch((0, 0)))
    assert row["outcome"] == "transferred"
    assert row["before"]["load"] == row["after"]["load"] == [1, 1]
    assert row["before"]["electric"] == row["after"]["electric"] == [0]
    assert row["before"]["reserve2"] == [7, 6] and row["after"]["reserve2"] == [6, 7]
    assert all(r["kind"] == "readiness" for r in reads)
    for h, r in zip((0, 6), ready, strict=True):
        raw = r * hands[h]
        np.testing.assert_allclose(
            abs(np.vdot(raw, law.hands[h])), np.linalg.norm(raw), atol=1e-12, rtol=0
        )
    return row


def compare(graph, loads, bit, x_home):
    law, op = prepare(graph, loads, bit, x_home)
    branches, classical = pair_branches(law, op)
    ray = np.kron(law.hands[0], law.hands[1])
    table = distribution(branches, [ray])
    observed, native_checks, post = direct(law, op, table)
    # The inserted algebraic S commutes with the two readiness filters and
    # squares to identity. Thus K S is exactly the omitted-sign comparison.
    # It is a counterfactual calculation, not a prepared entangled input.
    removed = distribution(branches, [duet.STRICT_SIGN @ ray])
    # Local lower/upper dephasing with the same local probabilities.
    blocks = (IDENTITY - duet.DOUBLET, duet.DOUBLET)
    diagonal = distribution(branches, [np.kron(a, b) @ ray for a, b in product(blocks, repeat=2)])
    np.testing.assert_allclose([removed.sum(), diagonal.sum()], observed.sum(), atol=1e-12, rtol=0)
    positive = summarize(observed, x_home)
    band = summarize(observed[1:2, 1:2], x_home)
    no_sign = summarize(removed, x_home)
    dephased = summarize(diagonal, x_home)
    floor = (1 - duet.STRENGTH) / 3
    visibility = floor + 2 * sqrt(floor * (floor + duet.STRENGTH))
    np.testing.assert_allclose(
        positive["x_given_lower_or_upper"], [visibility, -visibility], rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(band["x_given_lower_or_upper"], [1, -1], rtol=0, atol=1e-12)
    np.testing.assert_allclose(
        no_sign["x_given_lower_or_upper"], [visibility, visibility], rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(dephased["x_given_lower_or_upper"], [0, 0], rtol=0, atol=1e-12)
    np.testing.assert_allclose(observed[1, 1].sum() / observed.sum(), floor**2, rtol=0, atol=1e-12)
    assert classical["before"]["load"] == list(loads) and classical["after"]["load"] == [1, 1]
    assert classical["after"]["electric"] == [1 if loads == (0, 2) else -1]
    assert classical["before"]["reserve2"] == [6, 6] and classical["after"]["reserve2"] == [7, 7]
    setting = (duet.OFFER_WEIGHTS[0] / 60) / float(touch(law, {0, 1}))
    return dict(
        inputs=list(loads),
        predeclared_setting=bit,
        x_home=x_home,
        native_positive_branches_checked=native_checks,
        both_ready_probability=float(observed.sum()),
        middle_work_pair_given_ready=float(observed[1, 1].sum() / observed.sum()),
        ordinary=positive,
        middle_work_pair=band,
        removed_sign=no_sign,
        dephased=dephased,
        first_shared_question_signed_mean=float(setting * observed.sum() * positive["xz"]),
        strict_receipt=classical,
        outgoing_work=reserve_followup(post),
    )


def same_input_witness(graph):
    """Use each native work answer as a noisy Z tag with both phase X reads."""
    law, op = prepare(graph, (0, 2), 1, None)
    branches, _ = pair_branches(law, op)
    ray = np.kron(law.hands[0], law.hands[1])
    table, checks, _ = direct(law, op, distribution(branches, [ray]))
    removed = distribution(branches, [duet.STRICT_SIGN @ ray])
    work_z = np.array([1, 0, -1]) / duet.STRENGTH

    def pair_readings(weights):
        probabilities = weights / weights.sum()
        return [
            float((probabilities * X[None, None, :, None] * work_z[None, :, None, None]).sum()),
            float((probabilities * work_z[:, None, None, None] * X[None, None, None, :]).sum()),
        ]

    effects = pair_readings(table)
    control = pair_readings(removed)
    floor = (1 - duet.STRENGTH) / 3
    visibility = floor + 2 * sqrt(floor * (floor + duet.STRENGTH))
    np.testing.assert_allclose(effects, visibility, rtol=0, atol=1e-12)
    np.testing.assert_allclose(control, 0, rtol=0, atol=1e-12)
    return dict(
        native_positive_branches_checked=checks,
        xz_zx=effects,
        removed_sign=control,
        score_sum=sum(effects),
        calibrated_separable_bound=visibility,
    )


def signed_load_words():
    table = []
    for a, b, bit in product(range(3), range(3), range(2)):
        incoming = a, b
        outgoing = duet.balanced(a, b, bit)
        before = [incoming.count(0), incoming.count(2)]
        after = [outgoing.count(0), outgoing.count(2)]
        delta = [y - x for x, y in zip(before, after, strict=True)]
        assert delta == ([-1, -1] if abs(a - b) == 2 else [0, 0])
        assert a + b == sum(outgoing)
        table.append(
            dict(loads=list(incoming), setting=bit, next_loads=list(outgoing), delta_counts=delta)
        )
    return table


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    return dict(
        signed_load_words=signed_load_words(),
        same_input_witness=same_input_witness(graph),
        comparisons=[
            compare(graph, loads, bit, home)
            for (loads, bit), home in product((((0, 2), 1), ((2, 0), 0)), range(2))
        ],
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Strict comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
