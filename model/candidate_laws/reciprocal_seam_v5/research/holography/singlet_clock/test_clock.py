"""Cross the two clocks, their calibration and their negative controls."""

from fractions import Fraction
from itertools import permutations
import json

import numpy as np
import pytest
from scipy.spatial.distance import cdist

from . import audit
from . import inverse as inv
from . import ordinary as a
from . import records, replay, spectrum as s
from . import charge as c


def receipt():
    return json.loads((replay.HERE / "result.json").read_bytes())


def test_new_releases():
    data = records.experiment()
    assert data == audit.read()
    assert len(set(sum(a.draws(), []))) == 16


def test_recover_and_forecast():
    got = audit.report()
    assert got["missed_questions"] == [0, 159, 155]
    assert got["missed_dates"] == [0, 16, 16]
    assert got["largest"] < a.tolerance(a.HELD_N)
    assert got["risk"] < 2e-14
    assert got == receipt()


def test_calibrated_grid_and_close_pair():
    bank = np.vstack([a.questions(o, a.WATCH, a.native) for o in range(4)])
    # Independent exhaustive pairwise check, with no nearest-neighbour index.
    nearest = []
    for i in range(0, len(bank), 128):
        d = cdist(bank[i:i+128], bank)
        d[np.arange(128), i+np.arange(128)] = np.inf
        nearest.extend(d.min(axis=1))
    assert min(nearest) > .004458
    assert round(min(nearest), 8) == receipt()["separation"]
    # A finite set of componentwise intervals can admit two dates.
    example = bank.reshape(4, -1, 12)
    mid = example[1, [2618, 2895]].mean(axis=0)
    assert a.dates(np.rint(mid*a.WATCH_N), example) == [[1, 2618], [1, 2895]]


@pytest.mark.parametrize("o", range(4))
def test_late_columns_and_filters(o):
    for word in (a.WATCH, a.HELD):
        x = a.questions(o, word, a.native)
        y = a.questions(o, word, a.fresh)
        assert abs(x-y).max() < 1e-9
    # Compare compressed Collider output with the direct exponential, ordered by price.
    _, u, d = c.sweep(o)
    lines = s.calibrate(u, d)
    s.isolate(o, lines)
    w, v = s.simulator(o)
    assert np.linalg.norm((v*w) @ v.conj().T-u) < 1e-10
    waits = [0, records.EXTRA, *a.draws()[o]]
    raw = s.response(o, w, v, waits)
    exact = s.response(o, lines.phases, lines.vectors, waits)
    assert abs(raw-exact).max() < 1e-8
    assert abs(raw).min() > .00023
    # The registered random delay that loses its identity cannot supply a date.
    row = audit.read()["runs"][o]
    with pytest.raises(ValueError, match="zero"):
        inv.spectral_dates(o, row["reference"], row["scrambled"])


def test_delay_formula_and_resolution():
    for ref in (*s.OUTER, *s.INNER):
        assert abs(s.window(ref)) < 1e-50
    # Multiply the geometric factors by binary doubling without any sinc evaluation.
    grid = np.r_[0., 1e-8, -5e-8, 2e-7, 5e-3, s.INNER]
    part = np.ones_like(grid, complex)
    for k in range(22):
        part *= (1+np.exp(1j*grid*(2**k)))/2
    assert abs(s.window(grid)-part**s.REPEATS).max() < 1e-8
    assert inv.radius() < 3e-6
    assert inv.radius(2**38) > .0003
    # The means depend on shifted counts only through the phase of a signed gap.
    assert 5.1e-8*records.EXTRA < np.pi


def possible(x, y):
    """Outer intervals with rational endpoints, in billionths of a radian."""
    turns = 6283185307
    allowed = [(0, 1000)]
    for (a0, da), (b0, db) in zip(x, y, strict=True):
        assert a0 > da and b0 > db
        remaining = []
        for lo, hi in allowed:
            count = 1+int((hi*(a0+da)+b0+db)//turns)
            for k in range(count):
                for b in (-b0, b0):
                    l = max(lo, Fraction(k*turns+b-db, a0+da))
                    h = min(hi, Fraction(k*(turns+1)+b+db, a0-da))
                    if l <= h:
                        remaining.append((l, h))
        allowed = remaining
    return allowed


def test_every_winding_and_permutation():
    bands = receipt()["bands"]
    frequencies = [[(abs(b["frequency"]), b["error"]) for b in row] for row in bands]
    for i, f in enumerate(frequencies):
        prices = [(b["price"], 8001) for b in bands[i]]
        assert any(l <= 1 <= h for l, h in possible(f, frequencies[3-i]))
        for y in permutations(f):
            assert not possible(prices, y)
            for j in range(4):
                if j not in (i, 3-i):
                    assert not possible(frequencies[j], y)
    # A wrapped positive case, independent signs and nontrivial relabelling.
    x = np.array([.7, .2, .5, .61])
    y = abs(inv.wrapped(x*32.5))
    err = np.full(4, 1e-7)
    assert any(l <= 32.5 <= h for l, h in inv.scaling(x, err, y, err))
    assert (3, 2, 1, 0) in inv.matchings(x, err, y[::-1], err)
