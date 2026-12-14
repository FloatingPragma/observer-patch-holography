"""Audit the entire stock sector, both mobile signs and the receiver controls."""

from itertools import product
import json
from math import comb, hypot, pi, sin
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import gap, gap_motion as motion
from .gap_meter import gap as measure

DATA = json.loads(Path(gap.__file__).with_suffix(".json").read_bytes())
MOTION = json.loads(Path(motion.__file__).with_suffix(".json").read_bytes())


def test_complete_readings():
    check(gap.read(), DATA)
    check(motion.read(), MOTION)
    assert DATA["electron_rest_energy"] is None
    assert len(set(map(tuple, DATA["routes"]))) == 16


def contains(interval, value):
    assert interval[0] < value < interval[1]


def block(ns, f):
    """Price a full occupancy block using the all-left sharp representative.

    Independently compute each flux from the sharp prefix charge. One contact
    per mixed cell contributes two eigenvalues, all choices counted.
    """
    field = np.array([f, -3-f]*8)[:-1]
    sharp = np.ravel([[n > 0, n == 2] for n in ns])
    moved = np.minimum(np.arange(1, 16), 8)-np.cumsum(sharp)[:-1]
    actual = field+3*moved
    baseline = (actual @ actual-field @ field)/108
    spectrum = np.array([baseline])
    for i, n in enumerate(ns):
        if n == 1:
            e = actual[2*i]
            g = pi/4
            local = np.linalg.eigvalsh([[g, -g], [-g, g+((e+3)**2-e**2)/108]])
            spectrum = np.add.outer(spectrum, local).ravel()
    return spectrum


@pytest.mark.parametrize("row", DATA["panels"])
def test_full_generator_and_release(row):
    f = row["field"]
    assert row["bridge"] == -3-f
    g, d = pi/4, (2*f+3)/72
    w = hypot(g, d)
    delta = 2*(w-g)
    spectra = {n: block(n, f) for n in product(range(3), repeat=8) if sum(n) == 8}
    assert len(spectra) == 1107
    values = np.sort(np.concatenate(list(spectra.values())))
    assert len(values) == comb(16, 8)
    np.testing.assert_allclose(values[:16], -delta, atol=1e-14, rtol=0.)
    assert values[16] == 0 and abs(values[17]-1/6) < 1e-14
    assert values[18] > .23
    for ns, prices in spectra.items():
        assert (min(prices) < 0) == (sum(ns[4:]) == 1)
    result = row["reading"]
    for name in ("local_gap", "clock_gap", "mobile_gap"):
        contains(result[name], delta)
    contains(result["bridge"], -2*d)
    contains(result["extra_pair_price"], 0)
    assert max(map(abs, result["extra_pair_price"])) < 2.4e-10
    for name in ("predicted_inertia", "transferred_inertia"):
        contains(result[name], sin(2*w)*(w/(g*sin(w)))**2)
    assert max(abs(np.subtract(row["held_one"], row["half_exchange_one"]))) > .29
    # The unconfined bulk line differs from the free finite arm's lowest line.
    assert -row["lowest_finite_transfer_per_sweep"]/2 > delta+.00018
    assert -row["finite"]["angle"][1]/2 > delta+.00018
    assert row["finite"]["launch_weight_on_transfer"][0] > .007


@pytest.mark.parametrize("index", range(4))
def test_direct_sum_and_signed_motion(index):
    row = DATA["panels"][index]
    r = MOTION["panels"][index]
    assert r["field"] == row["field"]
    rates = np.asarray(r["rates"])[r["index"]]
    g = pi/4
    d = (2*r["field"]+3)/72
    # The two local orders meet at a between-cell link with opposite phases.
    link = gap.expm(-1j*np.array([[g, -g], [-g, g+2*d]]))
    for trial in r["tests"]:
        k = trial["pitch"]
        phase = np.diag([1, np.exp(1j*k)])
        turn = phase @ link @ phase.conj().T @ link
        joint = np.exp(4j*d)*np.kron(turn, turn)
        measured = motion.kernel(rates, row["opening"], k)
        assert np.linalg.norm(measured-joint) < 3e-9
        angles = np.angle(np.linalg.eigvals(joint))/2
        a, b = sorted(angles[abs(angles) < .5])
        contains(trial["observed"][0], a)
        contains(trial["observed"][1], b)
        lower = b if abs(k) < .5 else a
        contains(trial["predicted"], lower)
        if k:
            assert lower < row["reading"]["clock_gap"][0]-.000099
    for first, second in r["required_intercepts"]:
        assert 1.45 < second[0] < second[1] < first[0] < first[1] < 1.49
    bad = rates.copy()
    bad[::2] = .5
    with pytest.raises(ValueError, match="action"):
        motion.resolve(bad, row["opening"], 0.)


def test_lost_reference_clock_slip_and_matched_control():
    with pytest.raises(ValueError, match="lowest"):
        measure(np.full((3, 4), .5))
    bank = np.array(DATA["panels"][0]["filtered"])
    bank[2] = bank[2, [0, 1, 3, 2]]
    with pytest.raises(ValueError, match="clock"):
        measure(bank)
    control = DATA["equal_gap"]
    base = DATA["panels"][0]["reading"]["clock_gap"]
    contains(control, sum(base)/2+2*DATA["equal_price"])
    assert control[0] > base[1]+.00039
    with pytest.raises(ValueError):
        gap.meter.price([0., .5])


def test_nonuniform_bridge_and_inventory():
    f, b = -1, -1
    links = gap.m.waves.wiring(False)
    source, _ = gap.m.flight(f, b, gap.m.visits(links))
    right = gap.m.terminal(b)
    unit = gap.matching(f, b)
    bank = gap.filter_bank(unit, source, right)
    # This wait shifts the line outside the calibrated long-delay window.
    with pytest.raises(ValueError, match="clock"):
        measure(bank[0])
    # Applying a common price to all eight lowers preserves every rate.
    assert np.max(abs(bank-gap.filter_bank(unit*np.exp(-8j*.237), source, right))) < 3e-10


def test_sparse_zero_write_and_reversal():
    links = gap.m.waves.wiring(False)
    for row in DATA["panels"]:
        base = gap.m.preparation(row["field"], row["bridge"])[1][0]
        balance = gap.m.exterior(links, base)
        assert gap.m.supply(links, balance) == row["strict"]
        writes = np.zeros(5120, dtype=int)
        for a, b, e in balance["fixed"]:
            writes[a] += e
            writes[b] -= e
        for (a, b), e in zip(gap.m.EDGES, base, strict=True):
            writes[a] += e
            writes[b] -= e
        for j, t in balance["held"]:
            writes[j] -= gap.m.CHARGE_THIRDS[t]
        writes[list(gap.m.PATH[:8])] += 3
        assert not np.any(writes)
        balance["fixed"] = [[b, a, -e] for a, b, e in balance["fixed"]]
        assert gap.m.supply(links, balance) == row["strict"]
    assert DATA["panels"][2]["strict"]["final"] == 0
