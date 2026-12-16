"""Can a cost on the first two seats imitate a fee on every active pair?"""

import json
from math import acos, hypot, pi

import numpy as np
from scipy.linalg import expm

from . import blind_gap as b
from . import wait_meter

FEE = 0.006


def readings(a, b):
    # Separate sharp inputs at 0, 7 and 2. The last return is held out.
    ab = b @ a
    aba = a @ ab
    return abs(np.array([a[1, 0], aba[0, 0], aba[7, 7], ab[2, 2]])) ** 2


def permanent(src, arm):
    sector, order = b.sg.guide(src, arm)
    # Counterfactual station potential paid also during the wait at 0.
    offset = np.diag([FEE, FEE, 0, 0, 0, 0, 0, 0])
    gates = [
        expm(-1j * (sector._generator(layer)[np.ix_(order, order)] + offset))
        for layer in sector.layers
    ]
    return readings(*gates)


def active_only(fit):
    # Independent forward replay of the fitted uniform line, no fee for waiting.
    gates = []
    for start in (0, 1):
        h = np.diag([0.0, 2 * fit["b"]] * 4)
        for i in range(start, 7, 2):
            h[i : i + 2, i : i + 2] += fit["exchange"] * np.array(
                [[1, -1], [-1, 1]]
            ) + fit["fee"] * np.eye(2)
        gates.append(expm(-1j * h))
    return readings(*gates)


def test_single_panel_accepts_wrong_activation():
    src = next(
        r for r in json.loads(b.sg.INPUT.read_bytes())["sources"] if r["entry"] == 1235
    )
    arm = next(r for r in src["settings"] if r["pattern"] == "uniform" and r["f"] == -1)
    obs = permanent(src, arm)
    fit = wait_meter.decode(*obs[:3], 1)
    replay = active_only(fit)
    np.testing.assert_allclose(replay[:3], obs[:3], rtol=0, atol=2e-11)
    g, d = pi / 4, 1 / 72
    actual = g + d - hypot(g, d) + FEE
    assert abs(fit["K"] - 0.01425957706) < 2e-9
    assert actual - fit["K"] > 0.0055
    assert obs[3] - replay[3] > 8e-6


def test_interior_return_and_mirror_expose_station_cost():
    # In the active-only model every pair has hop p. The only return
    # at two writes stays twice. The permanent potential changes hop 12.
    # Mirroring the fields must also leave the same mean phase g+fee
    # at both ends, since each local detuning contribution changes sign.
    data = json.loads(b.sg.INPUT.read_bytes())
    count = 0
    for src in data["sources"]:
        angles = {}
        for arm in src["settings"]:
            p, left, right, held = permanent(src, arm)
            assert abs(held - (1 - p) ** 2) > 6.46e-6
            angles[arm["pattern"], arm["f"]] = [
                acos(((1 - p) ** 2 + p * p * (1 - p) - r) / (2 * p * (1 - p) ** 1.5))
                for r in (left, right)
            ]
            count += 1
        for pattern in ("uniform", "balanced", "insert"):
            for f in (-1, 0):
                lmean, rmean = np.mean(
                    [angles[pattern, f], angles[pattern, -3 - f]], axis=0
                )
                assert abs(rmean - pi / 4) < 1e-12
                assert 0.00082 < lmean - rmean < 0.00083
    assert count == 108
