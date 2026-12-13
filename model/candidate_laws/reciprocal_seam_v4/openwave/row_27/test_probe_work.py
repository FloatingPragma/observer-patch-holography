"""Sharp bounds and a changed receiver, on the four-owner guide."""

from itertools import product
import json
from math import pi, sqrt

import numpy as np

from . import probe_work as w


RAW = json.loads(w.OUT.read_bytes())
PARENT = json.loads(w.m.OUT.read_bytes())
U = RAW["unit"]
G, X = pi / 4, 1 / 108
P = json.loads(w.m.src.OUT.read_bytes())["each"]["low"][1][0] / U


def test_replay_and_live_price_bounds():
    assert w.run() == RAW
    assert U == PARENT["unit"] == 10**12
    for low, high in product(("emitted", "parked"), repeat=2):
        dl, dh = int(low == "parked"), int(high == "parked")
        a = np.subtract(RAW["high"][high], RAW["low"][low]) / U
        v = a @ np.array([X, 2 * G])
        assert abs(v[0] - (X + G * dl)) < 1e-12
        assert abs(v[1] - (X * (1 + P) + G * ((1 + dl) / 2 - P * dh))) < 2e-12
        third = X * (1 + 2 * P - P**2) + G * ((1 - P) ** 2 + (1 - dh) * P / 2 - 1)
        assert abs(v[2] - third) < 2e-12
        assert v[1] > 0.01389 and v[2] < -0.37649
        if dl == dh:
            assert v[1] > 0.40658


def test_minimum_park_for_measured_modulation():
    a, _, _, _, up, down = PARENT["low"][2][1]
    # 919 tag at first arrival. Any unobserved residual arm can only
    # reduce the contrast. Upper bound its parked survival probability by one.
    e = 1e-5
    amp = sqrt(a / U + e)
    diff = (up - down) / U - 2 * e
    floor = (1 - sqrt(1 - (diff / amp) ** 2)) / 2
    assert floor > 0.494 and G * floor > 0.387
    assert up - down == U // 2


def test_additional_neutral_does_not_restore_interference():
    # In the parked alternative fill 925 as well. Give the emission
    # alternative a spectator outside the live contacts to equalize stock.
    # Even ignoring that exterior, the residual live words are disjoint.
    for high in (False, True):
        g = w.m.arm(high, True)
        for n in w.m.TICKS:
            remaining = {False: set(), True: set()}
            for word, flux, amp in zip(g.words, g.fluxes, g.evolve(n), strict=True):
                if not amp or word[-1] not in (0, 4):
                    continue
                remaining[word[-1] == 4].add((word[:-1], flux))
            assert remaining[True].isdisjoint(remaining[False])


def test_matched_initial_emission_and_local_analyser():
    phases = []
    for name, p in (("low", 0.5), ("high", P)):
        a, b, c, d = np.array(RAW[name]["local_port"]).T / U
        # Each effect already carries 1/2 from the analyser, with no splitter.
        z = (a - b + 1j * (c - d)) / 2
        assert abs(z[0] - 1j * p / 2) < 1e-12
        assert abs(c[0] - p) < 1e-12 and d[0] == 0
        assert min(abs(z[:2])) > 0.15
        phases.append(z)
    assert 0.13458 < np.angle(phases[1][1] * phases[0][1].conjugate()) < 0.13460
