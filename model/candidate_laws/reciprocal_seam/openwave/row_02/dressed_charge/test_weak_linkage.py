"""Independent flux replay, integer central price and finite product checks."""

from itertools import combinations, product
from math import sqrt

import numpy as np

from . import weak_linkage as w


def test_charged_route_without_a_fixed_intermediate_slot():
    links, _, _, faces, _ = w.chart()
    assert w.work(False) == 0 and w.work(True) == -2
    # Colour transposition across both chambers. Treat each of the 49
    # intermediate sharp labels explicitly. All other slots are untouched.
    goal = {(664, 667): 2, (664, 996): 1, (666, 667): 1, (644, 688): -1,
            (688, 691): 1, (665, 670): -1, (665, 998): -1}
    for extra in (False, True):
        start = {(i, 0): x for i, x in w.source()[1].items()}
        setup, transfers = w.route(extra)
        for i, j in setup:
            start[i], start[j] = start.get(j, 0), start.get(i, 0)
        assert [start[665, j] for j in range(3)] == [1 if extra else 4, 1, 1]
        assert [start[i, 0] for i in (644, 691, 996, 666, 688)] == [1, 1, 1, 0, 4]
        for x, y in product(range(7), repeat=2):
            data = {**start, (664, 0): x, (667, 0): y}
            flux = {(664, 667): 3}
            for i, j in transfers:
                v, u = data.get(i, 0), data.get(j, 0)
                data[i], data[j] = u, v
                key = tuple(sorted((i[0], j[0])))
                sign = 1 if i < j else -1
                flux[key] = flux.get(key, 0)+sign*(w.Q[u]-w.Q[v])
            assert flux == goal and (data[664, 0], data[667, 0]) == (x, y)
    # Advance arbitrary common transverse data by c3, with exactly opposite
    # changes on the two ends of each chart edge.
    c = np.array(faces, dtype=float)
    areas = np.abs(c).sum(axis=0)/6
    g = np.array([goal.get(e, 0) for e in links])
    rng = np.random.default_rng(433)
    e = rng.standard_normal(len(g))
    phi = rng.standard_normal(len(areas))
    one, two = e.copy(), e+g
    a, b = phi.copy(), phi.copy()
    for _ in range(9):
        a -= c.T@one/3
        b -= c.T@two/3
        one += c@(a/areas)/3
        two += c@(b/areas)/3
        np.testing.assert_allclose(two-one, g, atol=1e-13)
        np.testing.assert_allclose(a, b, atol=1e-13)
    # Omit the colour path through the two chambers.
    bad = g.copy()
    for edge, change in (((664, 667), 1), ((664, 996), -1), ((666, 667), -1)):
        bad[links.index(edge)] += change
    assert np.any(c.T@bad)


def test_all_pair_price_by_integer_residual():
    c = w.step.c
    _, lift, h = c.chamber()
    seed = np.rint(np.linalg.eigh(h)[1][:, 1]*2**25).astype(np.int64)
    assert np.dot(seed, seed) > 10**15
    # The next distinct eigenvalue is at least .048 away by the colour
    # certificate. This integer column has residual below .00001.
    residual = 10**6*(h@seed)-9951568*seed
    assert sum(int(x)**2 for x in residual) < 100*int(seed@seed)
    full = lift@seed
    center = sum(c.matrix(c.exchange(*p)) for p in combinations(range(12), 2))
    r = center@full-33*full
    assert 100*int(r@r) < int(full@full)
    np.testing.assert_allclose(center@c.line_basis(1), 33*c.line_basis(1), atol=1e-12)
    blank = np.repeat(w.step.hop.blank(), 9, axis=0)/3
    np.testing.assert_allclose(center@blank, 42*blank, atol=1e-13)


def test_held_out_arrivals_from_resolved_calibrations():
    data = w.run()
    out = w.replay(data)
    for name, value in (("edges", w.step.c.detector()[0][1]-(5-sqrt(5))), ("all", 45/22)):
        low, high = out["local"][name]["price"]
        assert low < value < high and high-low < .0001
        low, high = out["local"][name]["time"]
        assert low < w.TAU < high
    for name, lag in (("even", 0), ("tilt", 1/54), ("changed", 1/108)):
        low, high = out["field"][name]
        assert low < lag < high
    assert data["signs"]["fidelity"] > .9999
    for key, row in out["results"].items():
        name, pilot = key.split("/")
        assert sum(data["arrivals"][key]) <= w.TRIALS
        # Reconstruct outgoing amplitudes one pair at a time from the separate
        # finite pulse product in weak_step. Use swap eigenphases for the
        # independently selected-address amplitudes.
        even, odd = w.step.step(1/8, 1)
        stay, hop = (even+odd)/2, (even-odd)/2
        k = {"edges": ((5-sqrt(5))/30, w.step.c.detector()[0][1]/30),
             "all": (12/66, 16.5/66), "off": (0, 0)}[name]
        rot = np.exp(1j/(4*w.CLOCK))
        parts = [(rot-(rot-1)*v)**w.CLOCK for v in k]
        phase = np.exp(1j*{"even": 0, "tilt": 1/54, "changed": 1/108}[pilot])
        a, b = 1, 0
        for _ in range(w.WAITS):
            a, b = parts[0]*(a*stay+b*hop), parts[1]*phase*(a*hop+b*stay)
        p = abs(b)**2
        for limit in ("prediction", "measured"):
            assert row[limit][0] < p < row[limit][1]
    result = out["results"]
    assert result["off/even"]["measured"][0] > .0047
    assert result["off/tilt"]["measured"][1] < .000014
    assert result["edges/tilt"]["prediction"][0] > .0039
    assert result["all/tilt"]["prediction"][1] < .00011
    assert result["edges/changed"]["measured"][1] < .00004
