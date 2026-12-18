"""Check both active faces independently of the common-rate calculation."""

from math import sqrt

import numpy as np
import pytest

from ...law import prices
from ..law import Repair
from ..order import WEAK
from ..settling.contact import polar
from ..settling.words import FULL, carrier
from .law import faces
from .motion import score
from .release import bare, joint, labels, release, signals


def test_product_from_ordered_pairs():
    net = carrier(1)
    final = (polar(1, 3),)*80
    a, b, far = faces(net)
    repair = Repair()
    with pytest.raises(ValueError):
        joint(net, final, repair, a, far)
    expected = joint(net, final, repair, a, b)
    # Construct electric half prices and the shared magnetic terms at
    # every active home directly in the two-loop product basis.
    terms = {}
    for ring, left in ((a, True), (b, False)):
        for x in ring:
            term = np.zeros_like(expected)
            for i, j in np.ndindex(13, 13):
                k = 13*i+j
                term[k, k] = prices()[i if left else j]
                for sign in (-1, 1):
                    shifted = 13*((i+sign) % 13)+j if left else 13*i+(j+sign) % 13
                    term[k, shifted] -= .5/len(ring)
            terms[x] = term
    h = repair.coupling
    raw = (1+2*3*FULL*h)*sum(terms.values())
    for x, f in terms.items():
        raw += h/3*(f @ f)
        for y in net.neighbours[x]:
            if y in terms:
                raw -= h/6*(f @ terms[y])
    assert np.max(abs(raw-expected)) < 1e-12


def test_source_spectrum_and_no_postselection():
    net = carrier(1)
    final = (polar(1, 3),)*80
    probe, source, _ = faces(net)
    p = .39
    h = joint(net, final, Repair(), probe, source)
    t = .0107
    response = signals(h, t*4096, p)
    # After tracing out the source only its spectral probabilities enter.
    e, modes = np.linalg.eigh(bare(6))
    rates = 1+6*FULL/256-e/(90*256)
    by_line = [score(t*rate*bare(5), 4096) for rate in rates]
    for key, wave in labels(p).items():
        forecast = abs(modes.T @ wave)**2 @ by_line
        assert np.max(abs(forecast-response[key])) < 2e-10
    # The same mean gives no general identity between pure sums.
    small = np.eye(13)[0]
    other = np.eye(13)[2]
    plus, minus = ((small+sign*other)/sqrt(2) for sign in (1, -1))
    d = bare(6)
    assert abs(plus @ d @ plus-minus @ d @ minus) < 1e-14
    assert abs(np.linalg.norm(d @ plus)**2-np.linalg.norm(d @ minus)**2-.5) < 1e-13


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_broad_source_excludes_one_rate(level):
    net = carrier(level)
    for r, repair in ((2, WEAK), (3, Repair()), (3, Repair(branch="global"))):
        final = (polar(1, r),)*len(net.neighbours)
        out = release(net, final, repair)
        prediction = out["forecast"]
        assert abs(prediction["booked"]-prices()[3]/prices()[6]) < 1e-12
        assert prediction["shift_error"] < .015
        assert prediction["narrow"][1].low > prediction["broad"][1].high
        assert out["mean_rate_missed_by"]["narrow"] == 0
        for sign in ("positive", "negative"):
            assert out["mean_rate_missed_by"][sign] > (.8 if r == 3 else .16)
            assert out["held"][sign][1].high < out["held"]["narrow"][1].low
