"""Check the end sign, independent ambiguity and conditional calibration."""

from itertools import combinations
import json

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from . import clock_split as c


def test_two_sign_reader():
    stored = json.loads(c.OUT.read_text())
    assert stored["reference"] == 1557806145
    assert stored["endpoints"] == [1557806850, 1557806862]
    for k, q in enumerate(c.Q):
        # Positions 8 and 9 initially X,U. Cut zero, then −q on the swapped branch.
        pair = Sector([(8, 9)], {8: (5, 1, 0)[k], 9: 4}, [0])
        first = pair.words.index(((5, 1, 0)[k], 4))
        x = np.eye(2)[:, first]
        swap = np.eye(2)[pair.swaps[0]]
        signs = [(np.eye(2) + s * swap) / 2 for s in (1, -1)]
        for data in [None, *stored["synthetic"]]:
            pulse = np.zeros(2)
            if data is not None:
                lower, colour, u, edge = data["L_C_U_edge"]
                pulse[first] = u
                pulse[1 - first] = (lower, colour, 0)[k] - edge * q / 3
            step = expm(-1j * (4 * pair._generator([]) + np.diag(pulse)))
            rates = [
                np.linalg.norm(b @ np.diag(x + z * (swap @ x)) @ step @ a @ x) ** 2
                for z in (1, -1j)
                for b in signs
                for a in signs
            ]
            target = data["rates"][k] if data else c.signs(q * q / 27)
            np.testing.assert_allclose(rates, target, atol=3e-15, rtol=0)


def test_charge_attribution_for_arbitrary_exposures():
    # Enumerate every fixed-stock placement, even after rejoining. Each column
    # is one site exposure. All currents and electric readings are in thirds.
    count = 0
    gradient = np.diff(np.eye(10, dtype=int), axis=1)
    # Differences of the two planted assignments, in thousandths.
    shifts = {1: 13, -3: -39, 0: 0}
    costs = set()
    for lows in combinations(range(10), 2):
        for uppers in combinations(sorted(set(range(10)) - set(lows)), 2):
            q = np.array(
                [-3 if i in lows else 0 if i in uppers else 1 for i in range(10)]
            )
            flux = q.cumsum()[:-1]
            assert np.array_equal(
                [shifts[x] for x in q] + 13 * (gradient @ flux), np.zeros(10)
            )
            # Signed sharp booking at 8. The field cost can change nontrivially.
            delta = q[9] - q[8]
            assert (flux[8] + delta) ** 2 - flux[8] ** 2 == delta * (
                2 * flux[8] + delta
            )
            costs.add((flux[8] + delta) ** 2 - flux[8] ** 2)
            count += 1
    assert count == 1260 and costs == {0, 1, -1, 8, -8, 9, -9}


def test_controls_and_receipt():
    def compare(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for key in a:
                compare(a[key], b[key])
        elif isinstance(a, str):
            assert a == b
        else:
            np.testing.assert_allclose(a, b, atol=1e-13, rtol=0)

    data = c.report()
    saved = json.loads(c.OUT.read_text())
    one, two = saved.pop("synthetic")
    for a, b in zip(data.pop("synthetic"), (one, two), strict=True):
        compare(a, b)
    compare(data, saved)
    np.testing.assert_allclose(one["rates"], two["rates"], atol=2e-15, rtol=0)
    assert one["N"] > one["P"] and two["N"] < two["P"]
    solved = data["synthetic_inverse"]
    assert solved["N"] == pytest.approx(0.155)
    assert solved["P_if_positive"] == pytest.approx([0.082, 0.158])
    assert data["synthetic_L_plus_i_change"] > 0.000335
    for key, target in (("base", 0), ("charge", 0), ("quadratic", 0.4)):
        assert abs(data["parked"][key]["N"] - target) < 2e-11
    assert data["error_N"] < 0.000099 and data["error_P_upper"] < 0.000104


def test_clock_split_across_field_write_and_booking():
    # Use only the portable eleven-home extract. Count the electric flux on
    # all incident links of each home, including those outside the tree.
    from ..row_27 import rail_match

    faces = json.loads(rail_match.FACES.read_bytes())
    data = json.loads(rail_match.OUT.read_bytes())
    ids = [faces["homes"][name] for name in rail_match.NAMES]
    ports = {h: slots[:3] for h, *slots in data["local_rows"]}
    ix = rail_match.indices(faces)
    q = np.zeros((1320, 11), dtype=int)
    j = 0
    for low in range(11):
        for positives in combinations(sorted(set(range(11)) - {low}), 3):
            q[j, low] = -3
            q[j, list(positives)] = 1
            j += 1
    assert j == len(q)
    # One column per local exposure. Deltas on incoming and outgoing
    # darts have opposite signs. Initial tree flows from the leaf sums.
    electric = np.zeros((len(q), 11, 3), dtype=int)
    totals = q.copy()
    for a, b, *_ in reversed(data["edges"]):
        electric[:, a, ports[ids[a]].index(ids[b])] = -totals[:, b]
        electric[:, b, ports[ids[b]].index(ids[a])] = totals[:, b]
        totals[:, a] += totals[:, b]
    assert np.array_equal(electric.sum(axis=2), q)
    curl = np.zeros((len(q), len(faces["areas"])), dtype=int)
    for i, h in enumerate(ids):
        for k, v in enumerate(ports[h]):
            if v > 0:
                curl[:, ix[h, k]] += electric[:, i, k]
    # First magnetic write from zero. Work in units of 1/18 for the
    # new electric readings. The missing port at C lies on a merged face.
    magnetic = -2 * curl
    area = np.array(faces["areas"])
    assert not (magnetic % area).any()
    magnetic //= area
    live = 18 * electric
    for i, h in enumerate(ids):
        slots = [k for k, v in enumerate(ports[h]) if v > 0]
        for j, k in enumerate(slots):
            nxt = slots[(j + 1) % len(slots)]
            live[:, i, k] += magnetic[:, ix[h, k]] - magnetic[:, ix[h, nxt]]
    assert np.array_equal(live.sum(axis=2), 18 * q)
    b, c0 = 2, 3
    d = q[:, c0] - q[:, b]
    e0 = electric[:, b, 0]
    e1 = live[:, b, 0].copy()
    assert ids[c0] == ports[ids[b]][0] and ids[b] == ports[ids[c0]][2]
    assert np.array_equal(e1, -live[:, c0, 2])
    live[:, b, 0] += 18 * d
    live[:, c0, 2] -= 18 * d
    assert np.array_equal(live.sum(axis=2), 18 * q[:, [0, 1, 3, 2, *range(4, 11)]])
    work = d * (18 * e0 + e1 + 18 * d)
    assert len(set(work)) == 98
    assert np.count_nonzero(d * (e1 - 18 * e0)) == 732
