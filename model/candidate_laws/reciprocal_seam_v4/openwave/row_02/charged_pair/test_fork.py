"""Cross-check observer frequencies, trajectory count and the fixed-order ambiguity."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import fork as f

DATA = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())


@pytest.fixture(scope="module")
def links():
    return f.m.waves.wiring(False)


def test_fork():
    check(f.read(), DATA)
    assert DATA["electron_identified"] is False
    for p in DATA["panels"]:
        expected = complex(*p["expected"])
        assert abs(expected) > .0077
        for key, sign in (("registered", 1), ("odd", -1), ("disguised", -1), ("marked", 0)):
            rates = np.asarray(p[key])
            assert min(rates) >= 0 and max(rates) <= 1
            assert abs(f.harmonic(rates)/expected-sign) < 1e-12
        for key, gap in (("odd", .16), ("disguised", .26), ("half_exchange", .33)):
            assert max(abs(np.subtract(p[key], p["registered"]))) > gap


def test_two_extremes():
    # Keep temporary names only for counting permutations. No source or reader uses them.
    start = (f.C, f.D)
    paths = [(start, 0, "")]
    for n, j in enumerate(f.ORDER, 1):
        next_paths = []
        for pos, power, moves in paths:
            ends = len(set(pos) & {f.C, j})
            for hop in range(1+(ends == 1)):
                target = {f.C: j, j: f.C} if hop else {}
                out = tuple(target.get(a, a) for a in pos)
                degree = power + (f.PULSES.get(n) in out)
                next_paths.append((out, degree, moves+("x" if hop else str(ends))))
        paths = next_paths
    returning = [row for row in paths if set(row[0]) == set(start)]
    assert len(returning) == 11
    assert [r for r in returning if r[1] == 3] == [(start[::-1], 3, "1xxxxx0x")]
    assert [r for r in returning if r[1] == 0] == [(start, 0, "x01xx1x1")]


@pytest.mark.parametrize("panel", DATA["panels"])
def test_disguise_for_every_prefix(links, panel):
    s = f.prepare(links, panel["field"], panel["bridge"])
    usual = f.turns(s)
    rival = f.turns(s, odd=True, equal=1j)
    order = (f.C, *f.LEAVES)
    names = [tuple(k for k, i in enumerate(order) if w[s.owners.index(i)]) for w in s.words]
    lookup = dict(zip(combinations(range(4), 2), (0, 3, 2, 3, 2, 1), strict=True))
    start = np.array([1j**lookup[w] for w in names])
    phase = start.copy()
    product = np.eye(6)
    for k, j in enumerate(f.LEAVES, 1):
        fixed = np.array([(0 in w) == (k in w) for w in names])
        after = np.where(fixed, 1j*phase, phase)
        assert np.max(abs(rival[j]*phase[None, :] - after[:, None]*usual[j])) < 1e-13
        phase = after
        product = usual[j] @ product
    assert np.array_equal(phase, 1j*start)
    for v in np.eye(6):
        assert np.max(abs(s.evolve(3, v)-product@v)) < 1e-13


def test_equal_contacts_cancel(links):
    s = f.prepare(links, -1, -1)
    hopping = f.turns(s, odd=True, equal=1j)
    for k, j in enumerate(f.LEAVES):
        for i, w in enumerate(s.words):
            if s.swaps[k, i] == i:
                hopping[j][i] *= np.exp(1j*(k+.23)*(1+w[s.owners.index(j)]))
    assert abs(f.harmonic(f.rates(s, hopping))/f.prediction(s.fluxes[0])+1) < 1e-12


@pytest.mark.parametrize("panel", DATA["panels"])
def test_neutral_order_read_from_the_returns(links, panel):
    z = panel["neutral"]
    h = complex(*panel["expected"])
    for key, sign in (("ab", -1), ("ae", .5), ("be", .5), ("even", 1), ("quarter", 0)):
        assert abs(f.harmonic(z[key])/h-sign) < 1e-12
    minus, plus = np.array(z["ab"]), np.array(z["even"])
    assert max(abs(plus-panel["registered"])) < 1e-12
    assert max(abs(plus-minus)) > .32
    assert max(abs(minus-panel["odd"])) > .16
    assert max(abs(minus-panel["neutral_half"])) > .54
    assert max(abs((plus+minus)/2-z["quarter"])) < 1e-12
    for key in ("ae", "be"):
        assert max(abs((3*plus+minus)/4-z[key])) < 1e-12

    field, bridge = panel["field"], panel["bridge"]
    bare = f.prepare(links, field, bridge)
    s = f.with_upper(bare, f.m.preparation(field, bridge)[1][0][8])
    assert len(s.words) == 30
    gates = f.turns(s)
    # Check the operator on all three input seats, including off-diagonal entries.
    basis = []
    for j in (f.A, f.B, f.E):
        w = tuple(5 if i in (f.C, f.D) else 4 if i == j else 0 for i in s.owners)
        basis.append(s.words.index(w))
    parity = np.eye(3)[[1, 0, 2]]
    for pulse, relative in [(1j, -1), (-1j, 1), (1, 1j)]:
        v = f.neutral_source(s, pulse)
        assert abs(v[basis[0]]-relative*v[basis[1]]) < 1e-13
        assert abs(abs(v[basis[1]])**2-.5) < 1e-13
    for i, phase in enumerate(f.PHASES):
        v = np.eye(len(s.words), dtype=complex)[:, basis]
        for n, j in enumerate(f.ORDER, 1):
            v = gates[j] @ v
            if n in f.PULSES:
                index = s.owners.index(f.PULSES[n])
                v[[w[index] == 5 for w in s.words]] *= phase
        ret = v[basis]
        expected = ((plus[i]+minus[i])*np.eye(3)+(plus[i]-minus[i])*parity)/2
        assert np.max(abs(ret.conj().T@ret-expected)) < 1e-13


def test_odd_subspace_intertwines_all_three_contacts(links):
    s = f.prepare(links, -1, -1)
    z = f.with_upper(s, -1)
    # Ordered neutral seat pair, with the extra change of convention on B.
    embedding = np.zeros((30, 6))
    for k, w in enumerate(s.words):
        vacant = [j for j in (f.C, *f.LEAVES) if not w[s.owners.index(j)]]
        for i, upper in enumerate(vacant):
            labels = dict(zip(s.owners, w, strict=True))
            labels[upper], labels[f.E] = 4, 0
            j = z.words.index(tuple(labels[h] for h in z.owners))
            embedding[j, k] = (-1)**(i+int(f.B not in vacant))/np.sqrt(2)
    alt = f.turns(s, odd=True)
    for j, gate in f.turns(z).items():
        for k, w in enumerate(s.words):
            if w[s.owners.index(f.C)] == w[s.owners.index(j)] == 0:
                alt[j][k, k] *= -1j
        # A–E continues to pay its electric term even with no exchange.
        wait = np.exp(-1j*z.fluxes[0][-1]**2/f.PHASE_DENOMINATOR)
        assert np.max(abs(gate@embedding-wait*embedding@alt[j])) < 1e-13


def test_a_mark_preserves_all_flight_rates_and_destroys_the_price(links):
    # A separate experiment on the two arms. Copy the first transfer into an orthogonal bit.
    for field, bridge in f.m.SETTINGS:
        v, sweep = f.m.flight(field, bridge, f.m.visits(links))
        w = np.zeros((len(v), 2), complex)
        w[0, 0], w[1, 1] = v[:2]
        u = sweep(True, True)
        read = f.m.terminal(bridge)
        for n in range(1041):
            assert np.max(abs(abs(w.sum(axis=1))**2-(abs(w)**2).sum(axis=1))) < 1e-12
            if n < 19 or n in (1008, 1040):
                assert np.ptp(np.sum([read(a) for a in w.T], axis=0)) < 1e-10
                if n == 1:
                    assert np.ptp(read(w.sum(axis=1))) > .497
            w = u @ w
