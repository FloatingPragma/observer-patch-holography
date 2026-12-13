"""Independent local spectra, direct electric subtraction and release controls."""

from copy import deepcopy
import json
from itertools import product
from math import hypot, sin
from pathlib import Path

import numpy as np
import pytest

from . import pair as p


def test_sign_records_and_transfer_prediction():
    data = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
    p.check_replay(p.read(), data)
    fit = data["fit"]
    assert data["electron_rest_energy"] is None
    assert fit["slope"][0] < 9/108 < fit["slope"][1]
    assert fit["exchange"][0] < p.RATE < fit["exchange"][1]
    assert 0.00220 < fit["endpoint_pair"][0] < fit["endpoint_pair"][1] < 0.00222
    lo, hi = fit["next_loss"]
    assert hi-lo < 0.007
    for loss in data["loss"]:
        assert lo < p.mean(loss, (1, 0)) < hi
    for size, panel in enumerate(data["observations"], 1):
        for row in panel["records"]:
            price, radius = p.phase(row["signs"])
            scale = abs(2*row["outer"] - 3)
            bounds = fit["by_split"][str(scale)]
            # Extrapolate without refitting any of the fourteen test points.
            assert (size * fit["slope"][0] + bounds[0] - radius < price
                    < size * fit["slope"][1] + bounds[1] + radius)
    assert fit["by_split"]["1"][1] * 8 < fit["endpoint_pair"][0]


def test_one_control_event_across_the_whole_replay():
    saved = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
    replay = deepcopy(saved)
    row = replay["controls"]["no_field"][1][1]
    row[1] += 1
    with pytest.raises(ValueError, match="Incomplete"):
        p.check_replay(replay, saved)
    row[2] -= 1
    p.check_replay(replay, saved)
    for other in (row, replay["controls"]["copied"][0][0]):
        other[0] += 1
        other[2] -= 1
        with pytest.raises(ValueError, match="More than one"):
            p.check_replay(replay, saved)
        other[0] -= 1
        other[2] += 1
    replay = deepcopy(saved)
    measured = replay["observations"][0]["records"][0]["signs"][0]
    measured[0] += 1
    measured[1] -= 1
    with pytest.raises(ValueError, match="Record changed"):
        p.check_replay(replay, saved)


def test_two_independent_end_comparisons():
    _, links = p.wiring()
    for route, k in product(p.PATHS, range(4)):
        path = route[0]
        s = p.book(links, route, k)
        neutral, pair = p.prepare(s, path, k)
        # Reconstruct each price from the two field readings and the odd port.
        a, b = (k-3)**2 / 108, k*k / 108
        local = np.diag([a, b]) + p.RATE * np.array([[1, -1], [-1, 1]])
        ground = np.linalg.eigvalsh(local)[0]
        delta = a + b - 2*ground
        cost = delta + (len(path)-3) / 12
        for state, target in ((neutral, 2*ground), (pair, 2*ground + cost)):
            work = s.work(state, s.layers[0])["total"]
            assert abs(work/6 - target) < 1e-13
            np.testing.assert_allclose(s.evolve(1, state), state*np.exp(-1j*target),
                                       atol=1e-14, rtol=0)
        out = p.simulate(s, path, k)
        z = complex(*(a - b for a, b, _ in out))
        assert abs(np.angle(z) - cost) < 1e-13
        assert abs(abs(z) - p.RATE/hypot(2*p.RATE, b-a)) < 1e-13
        np.testing.assert_allclose(
            p.simulate(s, path, k, common=4.75), out, rtol=0, atol=1e-14
        )


def test_sharp_charge_loss_for_all_superpositions():
    _, links = p.wiring()
    path = p.PATHS[0][0]
    w = hypot(p.RATE, 1/24)
    survival = 1 - (p.RATE * sin(w) / w)**2
    for k in range(4):
        s = p.book(links, p.PATHS[0], k)
        charged = [p.at(s, *end) for end in (path[:2], path[-2:])]
        columns = np.eye(6)[charged]
        block = np.array([s.evolve(2, v)[charged] for v in columns])
        np.testing.assert_allclose(block.conj().T @ block, survival*np.eye(2),
                                   rtol=0, atol=1e-14)


def test_refusals_and_changed_law():
    data = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
    changed = data["controls"]
    for rows in changed["copied"]:
        with pytest.raises(ValueError, match="resolved phase"):
            p.phase(rows)
    for rows in changed["no_field"]:
        value, error = p.phase(rows)
        assert abs(value) < error
    fit = data["fit"]
    for j, rows in enumerate(changed["half_exchange"], 1):
        value, error = p.phase(rows)
        assert value + error < j * fit["slope"][0] + fit["endpoint_pair"][0]
    signs = data["observations"][0]["records"][0]["signs"]
    signs[0][-1] -= 1
    with pytest.raises(ValueError, match="Incomplete"):
        p.phase(signs)
