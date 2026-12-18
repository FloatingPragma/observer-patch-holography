"""Check the first-turn and clock predictions against independent word energies."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.linalg import expm

from .....reader import Band
from ...law import prices
from ..law import Repair
from ..order import WEAK
from ..settling.contact import polar
from ..settling.phase import send
from ..settling.words import BALANCED, FULL, HAND, MAX_WORD, carrier, energy
from .apparatus import checked, envelopes, prepare, rates
from .experiment import comparison, predict, survey
from .law import MATCHED, ORIGINAL, SQUARE, Kernel, faces, generator, profile
from .motion import appointment, mean, score, trial_count
from .reader import ONE, POWER, intervals, matrix, synchronized


@pytest.mark.parametrize("sign", [1, -1])
@pytest.mark.parametrize("settled", [True, False])
def test_full_word_differences(sign, settled):
    net = carrier(1)
    n = len(net.neighbours)
    q = sign*3
    final = (polar(sign, 3),)*n
    face, source, _ = faces(net)
    e = profile(net, (source, 5))
    ticks = rates(5)
    rule = Repair()
    data = prepare(net, final, rule, MATCHED, face, source, 5, ticks, settled=settled)
    base = MAX_WORD if settled else BALANCED
    words = np.full(n, base if sign > 0 else MAX_WORD ^ base)

    def cost(w):
        total = energy(net, np.full(n, q), w, rule)
        t = -q*HAND[w]
        return (total+e.sum()-rule.coupling*(t @ (e+e[net.neighbours].mean(axis=1))
                                             +e @ MATCHED.share(net, e)/2))

    for (x, i, name, y, j), value in data.matter.items():
        w = words.copy()
        if name == "reverse":
            w ^= MAX_WORD
        if name == "mate":
            w[x] ^= 1 << (i+1)
        if name == "stars":
            w[net.neighbours[x]] ^= 3 << i
        if y >= 0:
            w[y] ^= 1 << j
        before = cost(w)
        w[x] ^= 1 << i
        difference = (cost(w)-before)*ticks[face.index(x)]
        assert abs(value-(-difference if name == "reverse" else difference)) < 4e-12


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_frozen_predictions_and_nulls(level):
    net = carrier(level)
    for rule, r in ((WEAK, 2), (Repair(), 3)):
        final = (polar(1, r),)*len(net.neighbours)
        out = survey(net, final, rule)
        for key in ("locked", "unfiltered"):
            original = out["original"][key]["withheld"]
            assert original["retimed"]["factor"]["missed_by"] > .8
            assert original["control_missed_by"] == 0
            assert out["square"][key]["withheld"]["dispersion"] > 1e-7
            for name in ("matched", "hexagon", "balanced", "remote"):
                trial = out[name]
                row = trial[key]
                held = row["withheld"]
                length = len(trial["face"])
                gain = 1+2*rule.coupling*FULL*r*int(trial["settled"])
                delta = 0 if name == "remote" else rule.coupling*prices()[5]/(3*length*gain)
                assert row["relative"].low <= 1-delta <= row["relative"].high
                assert held["dispersion"] == held["largest_excess"] == held["missed_by"] == 0
                for when, drift in (("old_rates", False), ("new_rates", True)):
                    t = rates(length, drift)
                    for j, b in enumerate(row["instruments"][when]):
                        assert b.low <= t[0]/t[j] <= b.high
                if delta:
                    assert held["retimed"]["host"]["missed_by"] > .75
                else:
                    assert row["separation"] == 0
    assert not survey(net, final, Repair(0.))["resolved"]


def test_all_residues_and_matrix_exponential():
    net = carrier(1)
    final = (polar(-1, 3),)*len(net.neighbours)
    rule = Repair(branch="global")
    face, source, _ = faces(net, 6)
    d = 6*np.diag(prices())
    u = np.eye(13)[np.arange(-1, 12)]
    d -= .5*(u+u.T)
    for k in (MATCHED, SQUARE, ORIGINAL, Kernel(.4, -.25)):
        for winding in range(-6, 7):
            field = profile(net, (source, winding))
            actual = generator(net, final, rule, k, face, field, 0)
            gain = 1+rule.coupling*(6*FULL-k.neighbour*prices()[winding]/18)
            expected = gain*d-rule.coupling*(k.self_weight+2*k.neighbour/3)*(d @ d)/12
            assert np.max(abs(actual-expected+np.eye(13)*expected[0, 0])) < 2e-13
    trial = prepare(net, final, rule, MATCHED, face, source, -3, rates(6), settled=True)
    t = matrix(checked(trial.field))
    assert np.all(abs(t.centre-trial.block) <= t.radius)
    y = expm(-4096j*trial.block) @ ((np.eye(13)[0]+np.eye(13)[4])/np.sqrt(2))
    z = 2*y[4]*y[0].conjugate()
    assert np.max(abs(score(t.centre, 4096)-[z.real, z.imag])) < 1e-8
    for u in (-2, 0, 2):
        result = comparison(net, final, rule, MATCHED, winding=u, drift=False, settled=True)
        assert (result["locked"]["relative"].high < 1) == bool(u)


def test_refuse_missing_records_bad_calibrations_and_disagreement():
    net = carrier(1)
    n = len(net.neighbours)
    final = (polar(1, 3),)*n
    face, source, _ = faces(net)
    trial = prepare(net, final, Repair(), MATCHED, face, source, 0, rates(5), settled=True)
    data = envelopes(trial.matter)
    first = envelopes(trial.field)
    changed = data.copy()
    k = (0, 6, "base", face[1], 8)
    changed[k] = changed[k].scale(.999)
    with pytest.raises(ValueError):
        synchronized(face, changed)
    del changed[k]
    with pytest.raises(ValueError):
        synchronized(face, changed)
    k = (0, 8, "base", -1, -1)
    with pytest.raises(ValueError):
        predict(face, data, {**data, k: data[k].scale(1.001)}, first, 4096, n)
    with pytest.raises(ValueError):
        matrix({(0, 1): ONE})
    with pytest.raises(ValueError):
        Kernel(np.nan, 1.)
    with pytest.raises(ValueError):
        prepare(net, final, Repair(), MATCHED, face, face, 0, rates(5))
    with pytest.raises(ValueError):
        prepare(net, final, Repair(), MATCHED, face, source, 0, (.02,)*5)
    with pytest.raises(ValueError):
        intervals({0: send(.4)})
    seq = send(.4, power=POWER)
    with pytest.raises(ValueError):
        intervals({0: replace(seq, sine=seq.sine[:-1]+(2.,))})
    assert appointment(ONE, 4096) == 4096
    m = trial_count()
    assert mean((m, 0, 0, m)) == Band(.48, .52)
    with pytest.raises(ValueError):
        mean((m-1, 0, 0, 0))
