"""Cross-check the compressed insertion on explicit labelled words and the actual clocks."""

from fractions import Fraction
from itertools import permutations
import json
from math import sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply

from . import weak_colour as c


def test_replay_and_prices():
    data = json.loads(c.OUT.read_bytes())
    assert c.run() == data
    assert data["source"]["manifest_sha256"] == (
        "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac")
    assert data["source"]["work"] == dict(zip(("00", "10", "01", "11"),
                                              ("0", "1/18", "1/18", "1/9"), strict=True))
    lower = (11-sqrt(5))/2
    a, b = map(Fraction, data["certificate"]["second"])
    energy, _, _ = c.detector()
    assert abs(lower-energy[0]) < 1e-12 and a < energy[1] < b
    assert abs(energy[2]-5) < 1e-12
    for setting in data["settings"]:
        assert sum(setting["totals"]) + setting["other"] + setting["rejected"] == data["trials"]
        for k, peak in enumerate(setting["peaks"]):
            target = setting["gain"]*(energy[k]-(5-sqrt(5)))
            lo, hi = peak["price"]
            assert lo < target < hi and hi-lo < .013 and peak["floor"] > .004
    assert data["settings"][0]["reference"]["centre"] == 0
    assert data["settings"][1]["reference"]["centre"] == data["settings"][2]["reference"]["centre"] == 1545


def test_all_five_positions_and_actual_internal_edges():
    # Keep red, green, blue, lower and double distinguishable in all 95040 words.
    # No signed triple action is used in propagating these columns.
    e, _, vectors = c.detector()
    placements = np.array(list(permutations(range(12), 5)))
    rgb = placements[:, :3]
    ids = {tuple(t): i for i, t in enumerate(c.TRIPLES)}
    rank = np.array([ids[tuple(t)] for t in np.sort(rgb, axis=1)])
    offset = placements[:, 3]-(rgb < placements[:, 3, None]).sum(axis=1)
    sign = np.sign((rgb[:, 1]-rgb[:, 0])*(rgb[:, 2]-rgb[:, 0])*(rgb[:, 2]-rgb[:, 1]))
    columns = sign[:, None]*vectors[9*rank+offset, :2]/sqrt(48)
    np.testing.assert_allclose(columns.T @ columns, np.eye(2), atol=1e-13)
    powers = 12**np.arange(5)
    address = np.full(12**5, -1)
    address[placements @ powers] = np.arange(len(placements))
    total = np.zeros_like(columns)
    for i, j in c.angular.CELL_SEAMS:
        swap = np.arange(12)
        swap[i], swap[j] = j, i
        dest = address[swap[placements] @ powers]
        assert dest.min() >= 0
        total += (columns-columns[dest])/2
    np.testing.assert_allclose(total, columns*e[:2], atol=2e-14, rtol=0)
    # Symmetrizing the placement of L at fixed D leaves a partial return even
    # when joint symmetrization over D,L has zero weight.
    for keep, expected in ((4, [1, 1/64]), (3, [1, 1])):
        key = 12*(rgb @ powers[:3])+placements[:, keep]
        bank = np.zeros((12**4, 2))
        np.add.at(bank, key, columns)
        np.testing.assert_allclose((bank*bank).sum(axis=0)/8, expected, atol=1e-12, rtol=0)


def test_all_inputs_and_projection_without_orbit_compression():
    k = c.chamber()[0]
    e, weights, _ = c.detector()
    g = c.angular.actions()[0]
    four = sum(c.angular.w.ob.character(p)*c.matrix(c.action(p)) for p in g)/15
    for port in range(12):
        start = c.injection(port)/sqrt(2)
        projected = four @ start
        split = c.uniform(projected)
        for j, v in enumerate((split, projected-split)):
            assert abs(np.linalg.norm(v)**2-weights[:, j].sum()) < 2e-13
            if port == c.GATE:
                for t in (.125, 3.):
                    overlap = np.vdot(v, expm_multiply(-.5j*t*k, v))
                    assert abs(overlap - weights[:, j] @ np.exp(-1j*t*e)) < 1e-12


def test_uniform_mark_and_neutral_control():
    _, _, basis = c.detector()
    np.testing.assert_allclose(c.uniform(basis[:, :2]), basis[:, :2]*[1, 0],
                               atol=1e-12, rtol=0)
    assert c.angular_probes(1)["probe_rates"]["lower"][0] > 7.8e-5
    assert c.angular_probes(1)["probe_rates"]["negative"][0] > 1.4e-5
    # Replacing L by U leaves every exchange matrix identical. The selective
    # negative-single phase is then the identity on the complete support.
    for tag in (4, 5):
        inventory = (1, 2, 3, 6, tag)
        assert sum(c.relay.q.Q[t] for t in inventory) == (-3 if tag == 5 else 0)
        flags = [c.relay.q.Q[t] == -3 and t != 6 for t in inventory]
        assert sum(flags) == int(tag == 5)
