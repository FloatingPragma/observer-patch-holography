"""Replay actual seven-write turns and check the angular certificate independently."""

from itertools import product
import json
from math import pi

from flint import ctx
import numpy as np
from scipy.linalg import expm

from ...dynamics import CHARGE_THIRDS
from . import fragment_flight as flight
from . import return_twins as ex


def test_packet_bounds_and_positive_controls():
    data = ex.receipt()
    assert data == json.loads(ex.OUT.read_bytes())
    assert data["packet"]["variance_lower_rungs_squared"] >= 1159
    for x, y, z in product(range(69, 84), range(220, 235), range(371, 386)):
        assert 69 <= x and x + 128 <= y and y + 128 <= z <= 385
        assert abs(ex.walk.launch.price((x, z, y)) - 5605) < 1500
    # Other orders automatically miss a broad near-price window.
    assert 5601 + 7 * 217 - 27 * 128 < 5581 - 1900
    assert 5601 - 7 * 228 + 43 * 128 > 5605 + 1900
    assert ((1 - 0.909 / 1.00031) ** 0.5 + 0.006) ** 2 < 0.10
    assert np.cos(97 * (97 * 7 / 108 - 2 * pi)) - 97 * 5e-9 > 0.93


def test_ninth_return_terminal_fields():
    owners, slots, _ = ex.packet.work_order.chart()
    assert list(owners[315:317]) == [1557806524, 1557806513]
    assert list(owners[255:257]) == [1557806756, 1557806776]
    data = json.loads(ex.OUT.read_bytes())
    assert data["packet"]["failure_upper"] * 10**6 < 7 * data["scale"]
    homes = ex.homes()
    for name in ex.STARTS:
        for j in range(-97, 98):
            x, y, z = homes[data[name]["level"] - 5601 + j]
            assert x + 15 < y + 15 <= 315 < z - 15
            assert z - ex.RADIUS >= 275
    # Enlarge support by every possible crossing, ignoring interference.
    launch, last = {220, 221, 222}, set(range(275, 450))
    assert 7 * ex.LAGS == 63
    for t in range(63):
        for positions in (launch, last):
            positions.update(
                {
                    2 * i + 1 - j
                    for j in positions
                    for i in (j - 1, j)
                    if 4 <= i < 449 and slots[i] == t % 7
                }
            )
    assert max(launch) == 234 < 255 < 261 == min(last)
    charges = [CHARGE_THIRDS[k] for k in (1, 5, 2)]
    assert -3 + sum(charges) == -4 and -3 + sum(charges[:2]) == -5
    for left in product((0, 1), repeat=3):
        field = -3 + sum(q * bit for q, bit in zip(charges, left, strict=True))
        assert (field == -4) == all(left)


def test_direct_charge_propagation_for_both_signs():
    _, slots, _ = ex.packet.work_order.chart()
    record = json.loads(ex.OUT.read_bytes())
    sites, _, phase, gates = flight.prepare(205, 234, slots)
    ix = np.flatnonzero((sites == (220, 221, 222)).all(axis=1))
    v = np.zeros((len(sites), 6), complex)
    v[ix, :] = np.hstack([np.eye(3), np.eye(3)])
    for n in range(63):
        turn = gates[n % 7]
        for edge in turn[2]:
            assert not v[edge].any()
        flight.visit(v, phase, turn)
        if n % 7 == 6:
            for rank, name in [(1, "CLC"), (2, "CCL")]:
                for sign, col in [("even", rank), ("odd", rank + 3)]:
                    r, i = record[name][sign][n // 7]
                    # The rank solver strips the common 5601-rung phase.
                    direct = v[ix[rank], col] * np.exp(-1j * (n + 1) * 5601 / 108)
                    assert abs(direct - (r + 1j * i) / ex.SCALE) < 1e-10


def test_profiles_on_extreme_registered_centres():
    _, slots, _ = ex.packet.work_order.chart()
    cells = np.arange(4, 450)
    with ctx.workdps(150):
        for j, slope in enumerate(ex.packet.SLOPES):
            b = slope / 108
            block = expm(
                -1j * (np.diag([0, b]) + pi / 4 * np.array([[1, -1], [-1, 1]]))
            )
            for centre in [61 + 114 * j, 164 + 114 * j]:
                v, loss = ex.packet.mode(slope, 56, centre, slots)
                z = np.zeros(len(cells), complex)
                z[abs(cells - centre) <= 56] = list(map(complex, v))
                target = -1j * np.exp(-7j * b * (centre - 221)) * z
                for t in range(7):
                    x = np.flatnonzero(slots[4:449] == t)
                    z[x], z[x + 1] = block @ np.stack([z[x], z[x + 1]])
                    z *= np.exp(-1j * b * (cells - 221))
                    z[x + 1] *= np.exp(1j * b)
                assert np.linalg.norm(z - target) < float(loss) + 2e-12
