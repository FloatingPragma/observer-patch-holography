"""Check the paid peak, support, terminal frequencies and a physical bank."""

import json
from math import cos, pi, sqrt

import numpy as np

from . import paid_breakup as p

L = 2**18 - 1
C = cos(pi / (L + 1))
DATA = json.loads(p.OUT.read_bytes())


def test_replay_and_detector():
    now = p.run()
    for key, value in now.items():
        if key not in ("N", "P"):
            assert value == DATA[key]
            continue
        g, b = p.f.panel(key)
        # Rebuild the detector on all 2520 layout blocks from occupied ranks.
        words = g.data[0]
        holes = (words == 0).argmax(1)
        before = np.arange(10) < holes[:, None]
        colors = ((words == 1) & before).sum(1)
        assert np.allclose(
            (b[:, :360].power(2).sum(axis=1).A.reshape(-1, 5)).sum(1), colors == 3
        )
        tail = (holes > 0) & (holes < 9) & ((colors == 0) | (colors == 6))
        assert np.allclose(
            (b[:, 360:1440].power(2).sum(axis=1).A.reshape(-1, 5)).sum(1), 5 * tail
        )
        for j in [0, 1, 3, 4]:
            assert np.linalg.norm(g.signs[j] @ g.det + g.det) < 1e-11
        for label, row in value.items():
            fixed = DATA[key][label]
            assert row["retained"][0] == p.UNIT
            for field in row:
                if field == "receiver":
                    for k, (meter, record) in enumerate(
                        zip(row[field], fixed[field], strict=True)
                    ):
                        assert meter.keys() == record.keys()
                        for link, rates in meter.items():
                            np.testing.assert_allclose(
                                rates, record[link], rtol=0, atol=4
                            )
                        plus, minus = sum(
                            8 * (np.asarray(x) / p.UNIT - 0.5) for x in meter.values()
                        )
                        assert (
                            abs((3 * plus - minus) / 2 - fixed["switches"][k] / p.UNIT)
                            < 1e-7
                        )
                elif field == "visits":
                    for a, v in zip(row[field], fixed[field], strict=True):
                        np.testing.assert_allclose(a, v, rtol=0, atol=4)
                else:
                    np.testing.assert_allclose(row[field], fixed[field], rtol=0, atol=4)
            prices = np.array(
                [(e + pi / 2 * sum(rates)) / p.UNIT for e, *rates in fixed["visits"]]
            )
            np.testing.assert_allclose(
                prices, np.array(fixed["prices"]) / p.UNIT, rtol=0, atol=4e-9
            )
            np.testing.assert_allclose(
                np.diff(prices), np.array(fixed["switches"]) / p.UNIT, rtol=0, atol=8e-9
            )


def test_bounds():
    base = json.loads(p.REF.read_bytes())
    eps = 1e-8
    shift = 2 * sqrt(2 * (1 - C))
    assert (shift + 1e-5) ** 2 < eps
    bias = 8 * (1 - C * C)
    allowance = 8 * (shift + 1e-5) + bias + 0.00012

    def debit(a):
        return (sqrt(a * (1 - eps)) - sqrt(8 * eps)) ** 2 - bias

    assert debit(1.398) > 1.397
    for side, lo, hi, cap in [("N", 1.437, 1.441, 0.986), ("P", 1.482, 1.486, 1.263)]:
        assert debit(p.FLOOR[side] / 1000) > lo
        assert max(DATA[side]["triples"]["prices"]) / p.UNIT + allowance < hi
        for j, record in enumerate(base[side]):
            a, b, u, v = [
                sum(row[i] * (pi / 2 if k else 1) for k, row in enumerate(record[0]))
                / base["unit"]
                for i in range(4)
            ]
            m = (a + b) / 2
            delta = np.linalg.norm([a - m, u - m, v - m]) + 4 * 0.00012 + bias
            assert m + delta < cap
            if j == 3:
                assert m + delta < (0.507 if side == "N" else 0.503)
                assert lo - (m + delta) > (0.930 if side == "N" else 0.979)
            if side == "P" and j == 1:
                assert m - delta > 1.025
    assert max(DATA["P"]["weak_control"]["prices"]) / p.UNIT + allowance < 0.902


def test_two_pulses_and_payment():
    # Independently propagate a finite bank, two equal pulses and one paid
    # switch, using a D-like detuned doublet and an electric-only wait.
    g = pi / 4
    h = np.array([[9 / 108 + g, -g], [-g, 1 / 108 + g]])
    new = np.diag([9 / 108, 1 / 108])
    length = 7
    z = np.zeros(length + 2)
    z[1:-1] = np.sqrt(2 / (length + 1)) * np.sin(
        np.arange(1, length + 1) * pi / (length + 1)
    )
    bank = np.einsum("i,j,k,l->ijkl", z, z, z, z)
    prices, q = np.linalg.eigh(h)
    level, axes = np.linalg.eigh(new)
    meter = np.tensordot(np.r_[prices, level], np.indices(bank.shape), axes=1)
    x = np.array([1, 1j]) / sqrt(2)
    y = np.array([2, -1j]) / sqrt(5)
    a = (x - y) / np.linalg.norm(x - y)
    pulse = np.eye(2) - (1 + 1j) * np.outer(a, a.conj())
    v = pulse @ pulse
    assert np.linalg.norm(v @ x - y) < 1e-12

    def move(w, u, d):
        paths = np.einsum("ji,j...->i...", u, w)
        for i in range(2):
            paths[i] = np.roll(paths[i], d, axis=i + (2 if d == -1 else 0))
        return np.einsum("ji,i...->j...", u, paths)

    wave = move(x[:, None, None, None, None] * bank, q, 1)
    visit = (q * np.exp(-1j * prices)) @ q.T
    total = visit @ v
    final = move(np.einsum("ij,j...->i...", total, wave), axes, -1)
    debit = np.sum(meter * (bank**2 - (abs(final) ** 2).sum(0)))
    c = cos(pi / (length + 1))
    rho = (
        c**2 * np.outer(x, x.conj()) + (1 - c**2) * q @ np.diag(abs(q.T @ x) ** 2) @ q.T
    )
    assert (
        abs(debit + np.vdot(x, h @ x) - np.trace(new @ total @ rho @ total.conj().T))
        < 1e-12
    )

    # Repeat with a fresh register between pulse and switch. Measure both.
    old_bank = np.outer(z, z)
    old_value = np.tensordot(prices, np.indices(old_bank.shape), axes=1)
    charged = move(x[:, None, None] * old_bank, q, 1)
    paid = np.einsum("ij,j...->i...", q.T @ v, charged)
    for i in range(2):
        paid[i] = np.roll(paid[i], -1, axis=i)
    guide = q @ paid.reshape(2, -1)
    loss = np.sum(old_value * (old_bank**2 - (abs(paid) ** 2).sum(0)))
    assert abs(loss + np.vdot(x, h @ x) - np.trace(h @ guide @ guide.conj().T)) < 1e-12
    payment = 0.0
    for col in guide.T:
        if np.linalg.norm(col) == 0:
            continue
        batch = move((visit @ col)[:, None, None, None, None] * bank, q, 1)
        result = move(batch, axes, -1)
        payment += np.sum(
            meter * (bank**2 * np.vdot(col, col).real - (abs(result) ** 2).sum(0))
        )
    reduced = guide @ guide.conj().T
    dephased = (
        c**2 * reduced + (1 - c**2) * q @ np.diag(np.diag(q.T @ reduced @ q)) @ q.T
    )
    assert (
        abs(
            loss
            + payment
            + np.vdot(x, h @ x)
            - np.trace(new @ visit @ dephased @ visit.conj().T)
        )
        < 1e-12
    )
