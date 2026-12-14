"""Local reader, response on all six routes and a held centre comparison."""

from fractions import Fraction as F
import json
from math import log

import numpy as np

from . import marked_volume as m
from .history_check import compare
from .test_contact_clock import native


def test_reader_and_fixed_volume():
    # Every matrix on 291. Its dephasing parameter is a property of the reader.
    rays = list(m.g.f.v.settings())
    for unit in np.eye(9).reshape(9, 3, 3):
        result = sum(x @ unit @ x for x in rays) / 4
        assert abs(result - (unit + np.eye(3) * unit.trace()) / 4).max() < 1e-14
    a = F(101, 100)
    u, t, r = m.fractions(a)
    assert min(u, t, r) > 0
    o, i = (t + r) / 3, (2 * t + r) / 3
    assert (2 + 3 * (o + i)) / 4 == a
    assert (1 + 3 * (o - F(1, 3)) / 8) * a * a == 1
    # A=−2, V=0 on the tangent. Its independently measured centre energy
    # is eight, not four as on the unmarked, volume-matched tangent.
    assert 36 * F(2, 3) - 16 == 8


def test_held_energy_and_control():
    data = m.read()
    compare(
        data, json.loads(m.OUT.read_bytes()), (*data["trials"]["high"], *data["radial"])
    )
    for rec in data["trials"].values():
        assert abs(4 * rec["shape_slope"] - rec["energy"]) <= 3
        f, r = np.array(rec["gains"]) / m.UNIT
        assert abs(r[0] - 1 - (f[2] - 1) / 4) < 1e-10
        assert abs(r[1:] - f[:2]).max() < 1e-10
        assert rec["next_odd_change"][1] == 0
        assert abs(rec["next_odd_change"][0] / m.UNIT + (f[2] - 1) / 2) < 1e-10
        slope_v = 3 - r.sum()
        lhs = rec["entropy_linear"] / m.UNIT + log(2) * slope_v / 9
        assert abs(lhs - log(2) * rec["energy"] / m.UNIT / 24) < 1e-10
    fixed = data["trials"]["fixed"]
    assert fixed["volume"] == m.UNIT
    assert fixed["entropy_linear"] > 0 > fixed["entropy_delta"]
    assert data["radial"]["high"] == m.PACK([1.1, 1, 1.025, 1.025])
    assert data["radial"]["coherent"] == m.PACK([1, 1, 1.025, 1])
    rows = data["trials"]
    assert (rows["X"]["shape_slope"] - rows["Y"]["shape_slope"]) / m.UNIT == -0.05
    assert (rows["X"]["shape_slope"] - rows["high"]["shape_slope"]) / m.UNIT == 0.05


def test_six_actual_routes_with_291_reading():
    # Replay the held trial on all 243 columns, including the common phase.
    # Replace the sender only at the chosen count. Explicitly read 291 even
    # when the observer is supposed to be outside the relevant path.
    sources, _ = m.g.prepare()
    u, t, r = map(float, m.fractions(F(101, 100)))
    start = u * sources["same"] + t * sources["coherent"] + r * sources["reference"]
    expected = (
        np.array(json.loads(m.OUT.read_bytes())["trials"]["fixed"]["blank_tag"])
        / m.UNIT
    )
    a, b = native()
    eye = np.eye(3)
    grid = np.arange(243).reshape((3,) * 5)
    rays = list(m.g.f.v.settings())

    def read_291(rho):
        z = rho.reshape(3, 81, 3, 81)
        channel = sum(np.kron(p, p.conj()) for p in rays) / 4
        return np.einsum("ijab,akbl->ikjl", channel.reshape((3,) * 4), z).reshape(
            243, 243
        )

    def hits(rho, sender, receiver, age):
        x = np.moveaxis(grid, sender, 0).reshape(3, 81)
        rem = sum(rho[np.ix_(k, k)] for k in x)
        order = x.ravel().argsort()
        target = np.moveaxis(grid, receiver, 0).reshape(3, 81)
        ans = np.zeros(2)
        blank = None
        for tag in rays:
            for arm, insert in enumerate([eye / 3, tag]):
                if arm or blank is None:
                    trial = np.kron(insert, rem)[np.ix_(order, order)]
                    if age == 0:
                        trial = read_291(a @ trial @ a.conj().T)
                    trial = b @ trial @ b.conj().T
                    if age == 1:
                        trial = a @ trial @ a.conj().T
                    view = trial[target[:, :, None, None], target[None, None, :, :]]
                    local = np.einsum("iaja->ij", view)
                    if arm == 0:
                        blank = local
                ans[arm] += np.vdot(tag, local if arm else blank).real / 12
        return ans

    for age, rho in enumerate([start, read_291(a @ start @ a.conj().T)]):
        for route in range(3):
            sender = route + 2 * ((age + route) % 2)
            receiver = 2 * route + 2 - sender
            actual = hits(rho, sender, receiver, age)
            assert abs(actual - expected[age, route]).max() < 6e-11
