"""Check carrier, calibration, propagation and controls independently."""

from dataclasses import asdict, replace
import json

import numpy as np
import pytest
from scipy.sparse.linalg import expm_multiply

from ......reader import Band
from ....law import prices
from ...order import WEAK
from ...law import Repair
from ...settling.contact import polar
from ...settling.words import FULL, carrier
from ..apparatus import envelopes
from .calibration import emission, infer
from .evolution import evolve, launch, signs
from .experiment import decode, marker, plan, verify
from .operator import generator, layout


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_local_rates_both_directions(level):
    net = carrier(level)
    patch = layout(net)
    for repair, r in ((Repair(), 3), (WEAK, 2), (Repair(branch="global"), 3)):
        final = (polar(1, r),)*len(net.neighbours)
        for end, tick in ((0, .011), (2, .0095)):
            data = emission(net, final, repair, patch, end, tick)
            clock = infer(envelopes(data), len(patch.rings[end]))
            h = repair.coupling
            a = 1+2*h*r*FULL
            for b, price in zip(clock.price, prices(), strict=True):
                assert b.low <= tick*a*price <= b.high
            assert clock.magnetic.low <= tick*a <= clock.magnetic.high
            assert clock.interaction.low <= h/(tick*a*a) <= clock.interaction.high
            assert clock.error(patch) < 1e-6
    # Compare both end lengths. Levels 2 to 4 repeat the same local experiment.
    if level in (1, 4):
        for repair, r in ((Repair(), 3), (WEAK, 2)):
            final = (polar(1, r),)*len(net.neighbours)
            trial = verify(net, final, repair, verbose=level == 1)
            json.dumps(trial, default=asdict, allow_nan=False)
            assert trial["gear"].low <= .011/.0095 <= trial["gear"].high
            for row in trial["directions"]:
                assert row["marker"] == row["observed_marker"] == 5
                assert row["bit"]["copies"] <= 37
                assert row["bit"]["margin"] > 1.08


def test_independent_propagator_and_blocked_signal():
    net = carrier(1)
    final = (polar(1, 3),)*80
    patch = layout(net)
    n = len(final)
    for end in (0, 2):
        data = emission(net, final, Repair(), patch, end, .011)
        clock = infer(envelopes(data), len(patch.rings[end]))
        h = clock.operator(patch)
        initial = launch(end)
        direct = expm_multiply(-1j*150*h, initial)
        assert np.max(abs(signs(direct, end)-signs(evolve(h, 150, initial), end))) < 1e-9
        # A diagonal field law and the same contacts cannot relay the message.
        no_shift = emission(net, final, Repair(), patch, end, .011, magnetic=0.)
        calibration = infer(envelopes(no_shift), len(patch.rings[end]))
        observation = plan(patch, end, calibration, n)
        assert observation["marker"] is observation["bit"] is None
        assert np.max(abs(calibration.operator(patch).diagonal().imag)) == 0.
    separated = verify(net, final, Repair(), shared=False)
    for row in separated["directions"]:
        assert row["marker"] is row["bit"] is None
        assert max(g.high for g in row["held_contrasts"]) < .033


def test_bad_reports_and_ties():
    net = carrier(1)
    patch = layout(net)
    final = (polar(1, 3),)*80
    data = emission(net, final, Repair(), patch, 0, .011)
    bad = envelopes(data)
    bad[4] = bad[4].scale(1.002)
    with pytest.raises(ValueError):
        infer(bad, 5)
    with pytest.raises(ValueError):
        infer(envelopes(emission(net, final, Repair(0.), patch, 0, .011)), 5)
    with pytest.raises(ValueError):
        replace(patch, neighbours={**patch.neighbours, 0: (1, 2, 3)})
    tie = (Band(0., .4),)*4
    assert decode(tie) is None
    assert marker([tie]*8) == "unresolved"
    with pytest.raises(ValueError):
        marker([tie]*7)
    with pytest.raises(ValueError):
        generator(patch, np.zeros(12), 1., 1.)
