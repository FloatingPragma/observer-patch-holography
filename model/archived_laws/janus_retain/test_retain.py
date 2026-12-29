"""Check the law, a dishonest header and the branch that failed to restore."""

from itertools import product
import json
from pathlib import Path

import pytest

from ..janus import network
from ..janus_balance import menu, proof
from ..janus_balance.exact import Q
from ..janus_exchange.audit import digest
from . import audit, certificate, law, trial


def receipt(name):
    return json.loads(
        Path(__file__).with_name(name + ".json").read_text(encoding="utf-8")
    )


def test_repeated_axes_and_complete_sign_masses():
    assert certificate.exact_scores() == receipt("certificate")["scores"]
    for p, r in product(network.ports, repeat=2):
        assert len(list(certificate.two_steps(p, 0, r))) == 4


def test_endpoints_and_late_request():
    for p, q in product(network.ports, repeat=2):
        state = law.axis(p)
        assert law.update(state, q, 1, Q()) == state
        assert certificate.branches(p, state, q, Q()) == [Q(1) / 2] * 2
        w = network.side(p, q)
        assert law.update(state, q, w, Q(1)) == law.axis(network.pole(q, w))
        assert law.turn(p, law.axis(q), state) == law.axis(q)
        new = law.update(state, q, w)
        if abs(menu.dot(p, q)) != 1:
            assert new not in [law.axis(i) for i in network.ports]
        assert law.question(network.pole(q, w), new, 0, Q(1))[0] == law.balance.JOINT
    with pytest.raises(ValueError):
        law.update(law.axis(0), 0, -1, Q(1))
    with pytest.raises(ValueError):
        law.update(law.axis(0), 0, 1, Q(1) / 3)


def test_late_header_control():
    # A previous shortcut used a different header when no turn was needed.
    # Average the probabilities of observing that header on an antipodal pair.
    def leak(p):
        return sum(
            (1 + w * law.G * menu.dot(p, 0)) / 2
            for w in (1, -1)
            if law.update(law.axis(p), 0, w) == law.axis(network.pole(0, w))
        )

    assert (leak(0) + leak(network.opp[0])) / 2 == (1 + law.G) / 2
    assert (leak(1) + leak(network.opp[1])) == 0
    before, after = receipt("leak"), receipt("trial")
    for arm in ("once", "twice"):
        assert before[arm]["answers"] == after[arm]["answers"]
        assert before[arm]["sha256"] != after[arm]["sha256"]


def test_complete_correction_masses():
    for p, q, w in product(network.ports, network.ports, (-1, 1)):
        prior = (1 + w * law.G * menu.dot(p, q)) / 2
        tag = network.pole(q, w)
        y = law.update(law.axis(p), q, w)
        _, table = law.question(tag, y, q, law.G)
        corrected = law.correction(table, w)
        weights = proof.probabilities(corrected, tag)
        assert tuple(row.tag for row in corrected.outlets) == ((q, 1), (q, -1))
        assert prior * weights[int(w == 1)] == (1 - law.G) / 2
        assert prior * weights[int(w == -1)] == law.G * (1 + w * menu.dot(p, q)) / 2
        assert law.update(y, q, -w) == law.axis(p)


@pytest.mark.parametrize("arm", ["once", "twice", "corrected"])
@pytest.mark.parametrize("level", [0, 1])
def test_orders_and_audit(arm, level):
    double, correct = arm != "once", arm == "corrected"
    seed = receipt("trial")[arm]["first"]
    seen = set()
    for order in range(3):
        books = law.settle(level, seed, double, order, correct=correct)
        audit.replay(level, seed, double, books, correct=correct)
        seen.add(digest(books))
        assert len(list(trial.read(books, double))) == 20 * 4**level
    assert len(seen) == 1


def test_tamper():
    books = law.settle(0, 14224000, True, 0, correct=True)
    with pytest.raises(ValueError):
        audit.replay(0, 14224000, True, books)


def test_native_answers_can_fake_perfect_recovery():
    # Conditional mean of the sign along r. Multiply by (1 + g*z)/2
    # to see that all complete outcomes are affine in the preparation.
    g = law.G
    for p, n in product(network.ports, repeat=2):
        z = menu.dot(p, n)

        def reply(r):
            return (menu.dot(p, r) + g * menu.dot(n, r)) / (1 + g * z)

        assert reply(p) == 1 and reply(network.opp[p]) == -1
        assert all(abs(reply(r)) <= 1 for r in network.ports)
        norm = sum(reply(r) * reply(r) for r in menu.AXES) / 2
        if abs(z) != 1:
            assert norm > 1
            if z == -g:
                assert norm == Q(5) / 4


def test_five_transverse_preparations():
    for q in network.ports:
        g, t = law.G, law.T
        n = law.axis(q)
        ring = [law.axis(i) for i in network.ports if menu.dot(i, q) == -g]
        changed = [law.update(p, q, 1) for p in ring]
        assert len(changed) == 5
        for p, m in zip(ring, changed, strict=True):
            assert law.inner(m, n) == 0 and law.inner(m, m) == 1
            assert p == tuple(t * a - g * b for a, b in zip(m, n, strict=True))
        for i, j in product(range(6), repeat=2):
            assert sum(v[i] for v in changed) == 0
            assert 2 * sum(v[i] * v[j] for v in changed) == 5 * (
                menu.dot(menu.AXES[i], menu.AXES[j]) - n[i] * n[j]
            )
