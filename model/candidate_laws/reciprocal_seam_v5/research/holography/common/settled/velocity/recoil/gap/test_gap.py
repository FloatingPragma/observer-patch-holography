"""Check the launch, clock, arrival prediction and every short priority order."""

from itertools import permutations
import json
import os

from flint import arb
import numpy as np
import pytest
from scipy.linalg import expm

from ......seeded_replay import check_draws
from .. import line
from . import experiment as e, reader as r, source as s


def record():
    return json.loads(e.OUTPUT.read_bytes())


def test_complete_replay():
    root = os.environ.get("OPH_LDC_ROOT")
    # Collider JSON spells some whole numbers as integers instead of floats.
    expected = ("c2447a4aeb3e163d280a799d19229151f2c835c6b6a80af9f75e8a10dd988caa" if root else
                "5a8b33429304a39bd33a18aeabd453ca74c2efbd8ae99e8757eca76a81fb95c9")
    check_draws(record(), e.run(root), expected)


def test_launch():
    data = record()
    for name in s.SIZES:
        n = s.SIZES[name][-1]
        for j in (0, 3):
            p = data["plans"][name] if j == 0 else s.plan(name, j)
            row = data["preparation"][name+str(j)]
            assert p["homes"][:n] == s.route(name)[0][:n]
            assert .48 < row["success"] < .50
            assert np.prod(row["weights"]) == pytest.approx(row["success"], abs=2e-9)
            # Check the measured charge minus the electric divergence at
            # every home, including the donors, the drains and the clock.
            result = s.expected(p)
            q = np.array([s.Q[x] for x in result["word"]])
            for (a, b, _, _, _), flux in zip(p["visits"], result["fields"], strict=True):
                q[a] -= flux
                q[b] += flux
            np.testing.assert_array_equal(q, [s.Q[x] for x in p["stock"]])
            assert len(p["visits"]) == len(p["homes"])-1
            assert result["word"][j] == 5 and s.Q[5]-s.Q[4] == -3


def test_full_clock_and_mark():
    # Build the entire two-label orbit on ten homes. Disable the branch
    # exchange but keep its field. The line and H,Y factors must agree
    # on every joint input, including their off-diagonal coherences.
    entry = s.entry("world", 8)
    steps, pulse, hold = e.matrices(entry)
    edges = [(j, j+1) for j in entry["order"]] + [(1, 8), (8, 9)]
    entry_fields = [entry["initial"][j] for j in entry["order"]]
    sector = line.v.dynamics.Sector(edges, dict(enumerate([5]+[4]*7+[1, 4])),
                                    entry_fields+[0, 0])
    keep = [next(i for i, w in enumerate(sector.words) if w[j] == 5 and w[a] == 1)
            for j in range(8) for a in (8, 9)]
    blocks = list(line.sector(entry).layers) + [(8,)]
    for k, active in enumerate(blocks):
        gen = sector._generator(active)
        np.testing.assert_array_equal(gen[np.ix_(keep, np.setdiff1d(range(len(gen)), keep))], 0)
        if k < len(steps):
            predicted = np.kron(steps[k], np.diag(hold))
        else:
            phases = np.exp(-1j*(sum(a*a for a in entry_fields)+3*(np.arange(8)%2))/108)
            predicted = np.kron(np.diag(phases), pulse)
        np.testing.assert_allclose(expm(-1j*gen[np.ix_(keep, keep)]), predicted, atol=1e-13, rtol=0)


def analytic(b, delta=1/72):
    g = np.pi/4
    w = np.hypot(g, delta)
    a = np.arctan(delta*np.tan(w)/w)
    h = (b-2)*delta+2*a
    return r.Band(arb(float(np.arcsin(g*np.sin(w)/w))), arb(float(h)),
                  arb(float(g+h+delta-a)), arb(float(g)))


def test_all_priorities():
    for order in permutations(range(5)):
        entry = dict(tag=5, background=4, initial=[-1, -2, -1, -2, -1], order=order)
        mat = line.oph(entry)
        b = len(mat)
        reg = analytic(b)
        predicted, _ = reg.period(order, line.sector(entry).layers)
        full = np.linalg.multi_dot(list(mat[::-1]))
        full *= np.exp(1j*(np.pi/2+b*(sum(x*x for x in entry["initial"])/108+1/72)))
        alternate, _ = reg.period([0, 2, 4, 1, 3], (0, 1))
        for t in (1, 2, 5, 37):
            truth = np.linalg.matrix_power(full, t)
            np.testing.assert_allclose(abs(truth), abs(np.linalg.matrix_power(predicted, t)),
                                       atol=1e-12, rtol=0)
            np.testing.assert_allclose(np.diag(truth), np.diag(np.linalg.matrix_power(alternate, t)),
                                       atol=1e-12, rtol=0)


def test_held_motion_and_charge():
    data = record()
    rates = {}
    for key, shot in data["shots"].items():
        values = r.readings(data, key)
        assert not values["marked"].overlaps(values[3, 2][0])
        if key.endswith("_bare"):
            assert r.cosine(values) > 1
            continue
        if key.endswith("_neutral"):
            assert r.cosine(values).contains(1)
            continue
        b = len(shot["groups"])
        band, timer, failures = r.audit(data, key)
        assert not failures
        assert timer.step.contains(b/108)
        native = analytic(b, 1/24 if key.endswith("_steep") else 1/72)
        assert band.gap().overlaps(native.gap())
        assert band.speed2().overlaps(native.speed2())
        rates[key] = band.gap()/timer.step
    assert rates["world12"].overlaps(rates["sphere12"])
    assert rates["sphere40"].overlaps(rates["world12"])
    assert rates["sphere72"].overlaps(rates["sphere48"])
    assert rates["world8"] > rates["world12"] > rates["sphere48"] > rates["sphere80"]
    assert rates["sphere_steep"] > 2*rates["sphere80"]
    for pair in (("world8", "world12"), ("sphere40", "sphere48"), ("sphere72", "sphere80")):
        a = r.extra_hold(data, *pair)
        assert a.contains(1.5) and a.rad() < .002
    with pytest.raises(ValueError, match="interval"):
        r.extra_hold(data, "sphere48", "sphere72")


def test_failures_are_detected():
    data = record()
    values = data["shots"]["world12"]["readings"]
    values["3/23"] = values["3/41"]
    assert r.audit(data, "world12")[2]
    values["3/23"][0] += 1
    with pytest.raises(ValueError):
        r.audit(data, "world12")
