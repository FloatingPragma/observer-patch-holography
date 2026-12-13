"""Cross-check the calibrated charge detector, its field writes and both null tests."""

from itertools import permutations
import json
from math import pi
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from ....dynamics import Sector
from ....runner import check
from . import guide as g, meter, modes, weigh

DATA = json.loads(Path(weigh.__file__).with_suffix(".json").read_bytes())


def test_stored_endpoints_enclose_the_interval():
    iv = meter.iv
    for sign in (-1, 1):
        x = sign*iv.mpf("1.0000000000000000001")
        lo, hi = json.loads(json.dumps(meter.bounds(x)))
        assert iv.mpf(lo) <= x.a and iv.mpf(hi) >= x.b
    assert meter.bounds(iv.mpf([0, 1])) == [0., 1.]
    for p in (0., .125, .5, 1.):
        interval = meter.probability(p)
        assert 0 <= interval.a <= max(0, iv.mpf(p)-meter.EPS)
        assert min(1, iv.mpf(p)+meter.EPS) <= interval.b <= 1


def test_complete_replay_and_measurement_limits():
    check(weigh.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    assert [r["field"] for r in DATA["backgrounds"]] == [-1, 0]
    for run in DATA["backgrounds"]:
        answer = meter.report(run["panels"])
        assert answer["predicted_split"][1] < answer["measured_split"][0]
        a, b = answer["signed_inertias_at_one_milliradian"]
        assert a[1] < 0 < b[0]
        for local, wide, direct in zip(answer["from_one_milliradian"],
                                       answer["from_twenty_milliradians"],
                                       answer["at_rest"], strict=True):
            assert local[0] < np.mean(direct) < local[1]
            assert wide[1] < direct[0] or wide[0] > direct[1]
        for row in run["panels"]:
            bottom, top = row["separated_angles"]
            assert 0 < bottom < top < 2*pi
            for b in row["branches"]:
                assert b["residual"] < 1e-10
                assert 0 < b["relative_phase"]+run["reference_angle"] < bottom-0.05
                np.testing.assert_allclose(b["central_counts"], 0.2, atol=1e-12, rtol=0)
                assert min(b["central_seven"]) > .98
                assert abs(np.mean(meter.bounds(meter.phase(b["clock"][1:])))
                           - b["relative_phase"]) < 1e-10
                if row["milliradians"] == 0:
                    assert abs(b["current"]) < 1e-9
        for arm in run["prepared"]:
            assert len(arm["close"]) == 21 and min(arm["close"]) > .83
            assert 0 < arm["source_sign"] < .002
        end = run["unfiltered"][-1]
        assert end["count"] == 100 and end["close"] < .1 < .2 < end["marked"]


def test_all_5120_holders_and_every_lower_location():
    chart, graph = g.wiring()
    sites = np.array(chart["holders"])
    for run in DATA["backgrounds"]:
        balance = np.zeros(5120, dtype=int)
        assert sorted(label for _, label in run["held"]) == [1, 2, 3]
        for i, _ in run["held"]:
            balance[i] -= 1
        for a, b, e in run["fixed"]:
            assert graph.has_edge(a, b)
            balance[a] += e
            balance[b] -= e
        field = np.array(g.fields(run["field"]))
        assert not np.any(np.delete(balance, sites))
        for x in range(g.N):
            reads = field + 3*(np.arange(g.N-1) < x)
            q = balance[sites].copy()
            q[:-1] += reads
            q[1:] -= reads
            assert q[x] == -3 and np.count_nonzero(q) == 1


def test_centred_turns_against_exact_sector_on_every_four_link_order():
    rng = np.random.default_rng(1284)
    for order in permutations(range(4)):
        start = [0, 4, 5, 0, 0]
        field = [-1, 1, -3, 0]
        edges = [(i, i+1) for i in order]
        s = Sector(edges, dict(enumerate(start)), [field[i]+3*(i < 2) for i in order])
        layers = [[order[i] for i in m] for m in s.layers]
        x, y = np.transpose([(w.index(5), w.index(4)) for w in s.words])
        v = rng.normal(size=len(x))+1j*rng.normal(size=len(x))
        v /= np.linalg.norm(v)
        u = np.zeros((5, 5), complex)
        u[x, y] = v
        costs = np.array([s.electric[np.where(x == i)[0][0]] for i in range(5)])
        for layer in layers:
            g.drift(u, costs/2)
            g.turn(u, layer, np.diff(costs))
            g.drift(u, costs/2)
        np.testing.assert_allclose(u[x, y], s.evolve(len(layers), v), atol=1e-13, rtol=0)


def independent(raw, field, layers, common):
    """Exponentiate the full 39,800-word generator, without centred turns or alignment."""
    x, y = np.where(~np.eye(g.N, dtype=bool))
    position = np.full((g.N, g.N), -1)
    ids = np.arange(len(x))
    position[x, y] = ids
    values = np.asarray(field)+3*(np.arange(g.N-1)[None, :] < np.arange(g.N)[:, None])
    costs = (values**2).sum(axis=1)/108
    v = raw[x, y]
    for layer in layers:
        terms = [(ids, costs[x]+2*common)]
        for j in layer:
            live = (x == j) | (x == j+1) | (y == j) | (y == j+1)
            sub = ids[live]
            swap = np.arange(g.N)
            swap[j], swap[j+1] = j+1, j
            perm = position[swap[x[sub]], swap[y[sub]]]
            terms.append((sub, perm))
        rows, cols, data = [ids], [ids], [terms[0][1].copy()]
        for sub, perm in terms[1:]:
            data[0][sub] += pi/4
            rows.append(sub)
            cols.append(perm)
            data.append(np.full(len(sub), -pi/4))
        h = coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))))
        v = expm_multiply(-1j*h.tocsr(), v)
    out = np.zeros_like(raw)
    out[x, y] = v*np.exp(1j*len(layers)*(costs[g.X]+2*common))
    return out


def test_native_clock_with_stock_price_and_half_exchange_controls():
    layers = DATA["layers"]
    for f in (-1, 0):
        v = list(modes.candidates(f, pi))[1]
        ref, _ = modes.reference(f)
        initial = (ref+1j*v)/np.sqrt(2)
        device = g.Guide(layers, f)
        raw = device.align(initial, inverse=True)
        for shift in (0., .73):
            u = independent(raw, g.fields(f), layers, shift)
            np.testing.assert_allclose(device.align(u), device.release(initial),
                                       rtol=0, atol=2e-13)
        # Keep the preparation and analysis fixed and alter only the free visits.
        changed = g.Guide(layers, f, g.RATE/2)
        changed.advance(raw)
        difference = abs(device.align(raw))**2-abs(device.release(initial))**2
        assert np.sum(abs(difference))/2 > .1


def test_same_momentum_separation_clock_and_shifted_reference():
    for run in DATA["backgrounds"]:
        for row in run["panels"]:
            step = 2*pi/row["grid"]
            # Diagonalizing the single L and U blocks agrees with the trace envelope.
            assert abs(row["grid_minimum"] - row["separated_angles"][0] - step) < 2e-10
            for b in row["branches"]:
                obs = b["edge_clock"]
                lo, hi = meter.binding(obs, row["grid"])
                assert lo > .07
                ref = row["grid_minimum"]-run["reference_angle"]
                for joint, baseline in zip((obs[:2], obs[1:]),
                                            (b["clock"][:2], b["clock"][1:]), strict=True):
                    gap = -np.mean(meter.bounds(meter.phase(joint)))
                    assert lo < gap < hi
                    assert abs(gap+np.mean(meter.bounds(meter.phase(baseline)))-ref) < 1e-10
                # A surviving label removes the cross term at either quadrature.
                copied = [[(p+m)/2]*2 for p, m in obs[0]]
                with pytest.raises(ValueError):
                    meter.binding([copied, obs[1]], row["grid"])


def test_detector_requires_resolved_interference_and_independent_launches():
    with pytest.raises(ValueError):
        meter.fringe([[.1, .1]]*2)
    with pytest.raises(ValueError):
        meter.fringe([[.6, .6]]*2)
    with pytest.raises(ValueError):
        meter.report(DATA["backgrounds"][0]["panels"]*2)
    with pytest.raises(ValueError):
        meter.velocity({"right": [0., 1.1]})
