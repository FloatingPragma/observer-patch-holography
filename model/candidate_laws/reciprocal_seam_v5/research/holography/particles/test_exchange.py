"""Check the colour-blind reduction against the native release, including coherent states."""

from itertools import product

import numpy as np
import pytest

from ....base.electric import CHARGE_THIRDS
from ....base.release import Sector
from . import exchange as ex, forecast, pulse


def test_all_sharp_words_and_positions():
    stops = ex.STOPS+ex.TEST
    total = 0
    for tag in range(1, 6):
        for leaves in product(range(1, 6), repeat=3):
            bg, *rest = [CHARGE_THIRDS[k] for k in leaves]
            q = abs(bg-CHARGE_THIRDS[tag])
            if not q or rest != [bg, bg]:
                continue
            a, b, c = leaves
            x = [1, b == c, a == b, a == c, a == b == c, 0]
            rates = np.column_stack([ex.reader(q, stops, i) @ x for i in range(4)])
            assert np.max(abs(rates-ex.direct(tag, leaves, stops))) < 1e-11
            assert np.max(abs(rates.sum(axis=1)-1)) < 1e-11
            total += 1
    assert total == 62


def test_coherent_history_and_retained_copy():
    # A true v5 sector with distinct letters, including reference mixtures.
    sector = Sector([(0, j) for j in (1, 2, 3)], {0: 5, 1: 1, 2: 2, 3: 3}, [0]*3)
    inputs = [sector.words.index((5, *ex.WORDS[j][1:])) for j in ex.START]
    generator = np.random.default_rng(117)
    raw = generator.normal(size=(6, 8))+1j*generator.normal(size=(6, 8))
    raw /= np.linalg.norm(raw)
    rho = raw @ raw.conj().T
    u = ex.cycle(4)
    indices = [i for i, w in enumerate(ex.WORDS) if w[2] == 0]
    launch = np.eye(24)[:, ex.START]
    mark = np.eye(24)[indices].T @ np.eye(24)[indices]
    op = np.linalg.matrix_power(u, 3) @ mark @ np.linalg.matrix_power(u, 2) @ launch
    block = op[[i for i, w in enumerate(ex.WORDS) if w[3] == 0]]
    question = ex.coefficients(block.conj().T @ block)
    rates = ex.reader(4, ex.STOPS[:5]) @ ex.coordinates(rho)
    derived, _ = forecast.predict(4, ex.STOPS[:5], rates, np.ones(5), question[None])
    prob = 0.
    words = np.array(sector.words)
    for x in raw.T:
        initial = np.zeros(24, dtype=complex)
        initial[inputs] = x/np.linalg.norm(x)
        v = sector.evolve(6, initial)*(words[:, 2] == 5)
        final = sector.evolve(9, v/np.linalg.norm(v))
        prob += np.linalg.norm(x)**2*np.linalg.norm(v)**2*sum(abs(final[words[:, 3] == 5])**2)
    assert abs(prob-derived[0]) < 1e-11


def test_classical_equalities_miss_an_imaginary_cycle():
    r = ex.ACTION[3]
    states = np.array([np.eye(6)/6+s*1j*(r-r.T)/12 for s in (-1, 1)])
    assert np.min(np.linalg.eigvalsh(states)) > 0
    coords = np.array([ex.coordinates(a) for a in states])
    assert np.allclose(coords[0, :5], coords[1, :5])
    assert np.allclose(states[0].diagonal(), states[1].diagonal())
    assert np.max(abs(ex.reader(4) @ (coords[0]-coords[1]))) > .01
    for q in (1, 4):
        design, held = pulse.design(q)
        y = coords @ design.T
        v, radii, answer, _ = pulse.recover(q, y)
        assert np.max(abs(v-coords @ pulse.PROBES.T)) < 1e-9
        assert np.max(abs(answer-coords @ held[0])) < 1e-10
        assert pulse.compatible(v, radii).all()
        assert not pulse.sharp(v, radii).any()


def test_indispensable_questions_and_controls():
    _, difference = ex.missing_question()
    assert max(difference[:4]) < 1e-11 and difference[4] > .039
    with pytest.raises(ValueError):
        ex.certify(4, (4, 11, 29))
    for q in pulse.CONTRASTS:
        ex.certify(q, ex.STOPS[:5])
        ideal = ex.reader(q, ex.TEST)
        assert np.max(abs(ex.reader(q, ex.TEST, common=.25)-ideal)) < 1e-11
        assert np.max(abs(ex.reader(q, ex.TEST, offset=.001)-ideal)) > 1e-4
        rates = (ex.SCALAR if q == 3 else ex.STRATA) @ ideal.T
        assert np.all(pulse.ordinary(np.atleast_2d(rates)) == q)
    # Even within the wider contrast-four algebra a nonphysical Bloch vector fails.
    impossible = np.array([[0, 0, 0, -.5, .99, 0, 0, 1, 0, 0, 1.14]])
    assert not pulse.compatible(impossible, np.zeros(11))[0]
