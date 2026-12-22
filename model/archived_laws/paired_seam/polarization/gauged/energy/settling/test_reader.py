"""Check the readout without revealing the instrument's local duration or the law."""

from dataclasses import replace
from math import sin

import numpy as np
import pytest

from ...law import prices
from ..law import Repair
from ..order import WEAK
from .contact import polar
from .experiment import AXES, Setting, addresses, appointments, contrast, extent, face
from .phase import ORDER, Train, direct, fit, predicted, send
from .reader import read
from .transfer import predict
from .words import MAX_WORD, carrier, energy


def covers(band, value):
    assert band.low <= value <= band.high


def test_diagonal_cost_matches_full_word():
    net = carrier(1)
    n = len(net.neighbours)
    for sign in (-1, 1):
        final = (polar(sign, 3),)*n
        homes = addresses(net)
        clock, _, raw = appointments(net, final, Repair(), homes)
        q = np.full(n, 3*sign)
        for setting, train in raw.items():
            x, i = setting.reader, setting.mode
            word = np.full(n, final[0].word)
            if setting.change == "reverse":
                word[[x, *net.neighbours[x]]] ^= MAX_WORD
                word[x] ^= 1 << i
            if setting.change == "source":
                word[setting.other] ^= 1 << setting.other_mode
            loop = face(net, x) if setting.change == "loop" else None
            before = energy(net, q, word, loop=loop)
            word[x] ^= 1 << i
            difference = energy(net, q, word, loop=loop)-before
            covers(fit(train), difference*clock[x])
        # A perturbation outside the measured contact leaves this initial slope unchanged.
        base = contrast(net, final, Repair(), Setting(0, 0, "base"))
        assert contrast(net, final, Repair(), Setting(0, 0, "source", 12, 6)) == base


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_weight_clock_and_forecast(level):
    net = carrier(level)
    homes = addresses(net)
    x, a, c = homes
    weights = {u: extent(net, u) for u in homes}
    for repair, magnitude in ((Repair(), 3), (WEAK, 2)):
        final = (polar(1, magnitude),)*len(net.neighbours)
        for unfiltered in (False, True):
            clock, bounds, _ = appointments(net, final, repair, homes, unfiltered=unfiltered)
            result = read(bounds, homes, weights)
            covers(result["far_over_zero"], clock[c]/clock[x])
            covers(result["neutral_prediction"], 12*magnitude*clock[c])
            covers(result["coupling_times_step"], prices()[1]*repair.coupling)
            for i in AXES:
                band = result["exchange_in_steps"][i]
                covers(band, (8 if i < 6 else 12)*magnitude)
                assert band.high-band.low < .02
            for u, t in clock.items():
                covers(result["ticks_in_step_units"][u], t*prices()[1])
            for row in result["contacts"]:
                u, v = row["edge"]
                idx = tuple(net.neighbours[u]).index(v)
                for k, band in enumerate(row["spin_power_in_steps"]):
                    covers(band, 4*net.weight[u, idx, 0, k])
            if not unfiltered:
                out = predict(net, final, repair, result, x, a, clock[a])
                assert 0 < out["trials_per_component"] < 100000
            else:
                out = predict(net, final, repair, result, x, a, clock[a], checks=1)
            assert all(row["joint_lower"] > out["probability_lower"] > 0
                       for row in out["predictions"])


def test_controlled_trains_and_reader_rejection():
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    homes = addresses(net)
    weights = {u: extent(net, u) for u in homes}
    _, data, raw = appointments(net, final, Repair(), homes)
    _, rival, _ = appointments(net, final, Repair(branch="global"), homes)
    assert data == rival
    _, uncoupled, _ = appointments(net, final, Repair(0), homes)
    assert read(uncoupled, homes, weights)["exchange_in_steps"] is None
    biased = {}
    for key, train in raw.items():
        def shift(values, bias):
            return tuple(float(np.clip(v+bias, -1., 1.)) for v in values)

        picked = fit(Train(shift(train.cosine, -.019), shift(train.sine, .019)))
        assert data[key].low <= picked.low <= picked.high <= data[key].high
        biased[key] = picked
    covers(read(biased, homes, weights)["exchange_in_steps"][6], 36.)
    changed = Setting(homes[2], 8, "base")
    with pytest.raises(ValueError):
        read({**data, changed: data[changed].scale(1.02)}, homes, weights)
    with pytest.raises(ValueError):
        fit(replace(raw[changed], sine=()))
    with pytest.raises(ValueError):
        fit(send(3.14))


def test_unfiltered_stencil_against_noncommuting_pair():
    # A two-level generator with a transverse component and a diagonal split.
    x, z = .0011, .0034
    angle = 2*np.hypot(x, z)
    record = [z*sin(n*angle)/np.hypot(x, z) for n in range(1, ORDER+1)]
    covers(direct(record, angle, 1e-14), 2*z)
    with pytest.raises(ValueError):
        direct(record, 1., 0.)
    with pytest.raises(ValueError):
        predicted(-3.13)
