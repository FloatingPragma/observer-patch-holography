"""Check both decisions, the native menu bound and the full response construction."""

from itertools import product
import json
from pathlib import Path

import pytest

from ...janus import network
from .. import sign_channel
from ..exact import Q, ROOT
from . import fork, fork_trial as trial, law, waiting


def data():
    return json.loads(Path(__file__).with_name("fork.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("level", [0, 1])
def test_books(level):
    assert trial.collect(level) == data()[level]


def test_held_scores_and_wrong_booking():
    scores = list(trial.scores(data()))
    assert len(scores) == 10
    assert scores[4][3]+scores[9][3] == 92160
    assert all(abs(mean-predicted) < radius for *_, mean, predicted, radius in scores)
    assert scores[4][4]-scores[4][-1] > 2
    assert scores[9][4]+scores[9][-1] < 2
    with pytest.raises(ValueError):
        trial.inspect(0, 92, fork.settle(0, 91), trial.Counter())


@pytest.mark.parametrize("level", [0, 1])
def test_intervene_after_receipt(level):
    near = trial.audit.shells(level)[0]
    h, k = 0, 0
    j = near[h][k]
    i = near[j].index(h)
    seen = set()
    for seed in range(32):
        a = fork.settle(level, seed)
        b = fork.settle(level, seed, order=1, flip=(h, j))
        assert all(x[:2] == y[:2] for x, y in zip(a, b, strict=True))
        assert a[j][2].received == b[j][2].received
        assert a[h][2] == b[h][2]
        assert a[j][2].reply[i].x == -b[j][2].reply[i].x
        assert a[h][4].reply[k].q == b[h][4].reply[k].q
        arm = a[h][1].reply[k]
        for books in (a, b):
            choice = dict(books[h][3].received)[j][i]
            trial.read(arm, choice, books[h][3].reply[k], books[h][4].reply[k])
        if arm.q == 1:
            assert a[h][4].reply[k] == b[h][4].reply[k]
            if arm.x != arm.y:
                assert a[h][3].reply[k].w != b[h][3].reply[k].w
                seen.add("read")
        elif a[h][4].reply[k].w != b[h][4].reply[k].w:
            seen.add("change")
        if len(seen) == 2:
            break
    assert seen == {"read", "change"}


def test_sharp_menu_threshold():
    # An additional constant answer tests positivity of the pair of labels.
    for p in network.ports:
        m = fork.opening_mean(p)
        pairs = [(m, fork.BIAS)]+[trial.moments(p, q)[2:] for q in network.ports]
        width = sum(max(abs(a+t*b) for a, b in pairs) for t in (1, -1))
        assert width <= 1+13*ROOT/25
        if p == 4:
            assert width == 1+13*ROOT/25
            assert width == sum(trial.moments(p, q)[2]+sign*trial.moments(p, q)[3]
                                for q, sign in ((1, 1), (11, -1)))
        for eta in (Q(1), Q(2)/(1+13*ROOT/25)):
            lo = max(abs(eta*(a+b))-1 for a, b in pairs)
            hi = min(1-abs(eta*(a-b)) for a, b in pairs)
            assert (lo <= hi) == (eta*width <= 2)


def mean(rule):
    weights = sign_channel.counts(len(rule)-1)
    return 2*sum(x*y for x, y in zip(rule, weights, strict=True))-1


def test_all_openings_and_readers():
    eta, nu = fork.WEAK, fork.CLOCK
    assert eta*eta+nu*nu == 1
    assert mean(fork.coin(nu*fork.BIAS)) == nu*fork.BIAS
    for p in network.ports:
        v = law.direction(p)
        m = fork.opening_mean(p)
        assert mean(fork.coin(m)) == m
        assert mean(fork.coin(fork.BIAS)) == fork.BIAS
        for sign in (-1, 1):
            assert fork.continuation(p, sign, 0) == law.step(v, sign, True)
            assert fork.continuation(p, 0, sign) == (
                waiting.advance(v, 0, False) if sign > 0 else v)
        rows = {}
        for s, c in product((-1, 1), repeat=2):
            w = 1+nu*c*fork.BIAS
            prob = w*(1+s*mean(fork.coin(eta*m/w)))/4
            assert prob == (1+eta*s*m+nu*c*fork.BIAS)/4 > 0
            x = fork.continuation(p, eta*s, nu*c)
            assert law.inner(x, x) == 1
            rows[s, c] = prob, x
        assert sum(a for a, x in rows.values()) == 1
        for q in network.ports:
            _, base, weak, clock = trial.moments(p, q)
            terms = {}
            for (s, c), (a, x) in rows.items():
                answer = mean(fork.terminal(p, s*eta, c*nu, q))
                assert answer == law.inner(x, law.direction(q))
                terms[s, c] = a*answer
            assert sum(terms.values()) == base
            assert sum(s*z for (s, c), z in terms.items()) == eta*weak
            assert sum(c*z for (s, c), z in terms.items()) == nu*clock
            for sign in (-1, 1):
                assert (1+sign*m)*mean(fork.terminal(p, sign, 0, q)) == base+sign*weak
                assert (1+sign*fork.BIAS)*mean(fork.terminal(p, 0, sign, q)) == base+sign*clock


def test_phase_memory_with_the_complete_sign_history():
    # Ports 0 and 1 differ transversely. Check the contraction on every history,
    # including the different conditional weights of the second and third step.
    eta, nu, b = fork.WEAK, fork.CLOCK, fork.BIAS
    states = [(law.direction(0), law.direction(1), Q(1))]
    for _ in range(3):
        next_states = []
        for u, v, weight in states:
            assert law.inner(u, law.M) == law.inner(v, law.M)
            delta = law.mix(1, u, -1, v)
            for s, c in product((-1, 1), repeat=2):
                a = 1+nu*c*b
                mass = a+s*eta*law.inner(u, law.M)

                def step(x):
                    weak = law.step(x, s, True)
                    t = law.transport(x, True)
                    turn = law.mix(Q(1)/waiting.RATE, t, 1-Q(1)/waiting.RATE, x)
                    branch = turn if c > 0 else x
                    y = law.mix(eta*(1+s*law.inner(x, law.M)), weak, nu*(1+c*b), branch)
                    return law.mix(Q(1)/mass, y, (1-eta-nu)/mass, t)

                x, y = step(u), step(v)
                diff = law.mix(mass, x, -mass, y)
                assert law.inner(x, x) == law.inner(y, y) == 1
                assert law.inner(diff, diff) == (a*a-eta*eta*law.D)*law.inner(delta, delta)
                next_states.append((x, y, weight*mass/4))
        states = next_states
        assert sum(w for _, _, w in states) == 1
