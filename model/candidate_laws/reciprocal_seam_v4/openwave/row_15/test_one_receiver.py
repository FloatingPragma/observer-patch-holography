"""Discriminate the finite action from integrated price and predict another receiver."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import one_receiver as r

d = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
p = json.loads(Path(r.s.__file__).with_suffix(".json").read_bytes())
q = json.loads(Path(r.charge.__file__).with_suffix(".json").read_bytes())


def test_endpoint():
    r.verify(r.read(), d)
    assert d["sweeps"] == list(r.STOPS)
    # The two sign quadratures give the relative rotation from one receiver.
    h, k = [r.form(row[:4]) for row in d["upper"][:2]]
    z = k[0, 1] / h[0, 1]
    assert abs(h[0, 1]) > 0.095
    assert abs(abs(z) - 1) < 3e-8
    a = np.angle(z)
    assert abs(a - 0.23328419) < 5e-8
    rates = np.array(d["upper"])[:, 2] / r.s.UNIT
    diff = np.diff(rates[:4])
    assert abs(diff[1]) > 0.01
    assert abs((diff[0] + diff[2]) / (2 * diff[1]) - np.cos(a)) < 3e-7
    # Neither the full duration form nor its stationary part reproduces the beat.
    price = 32 * r.form(p["duration"])
    assert abs((price[0, 0] - price[1, 1]).real + 0.06210544) < 1e-7
    for j, n in enumerate(r.STOPS):
        u = np.diag([np.exp(-1j * a * n), 1])
        assert np.linalg.norm(u.conj().T @ h @ u - r.form(d["upper"][j][:4])) < 1e-7
    launch = r.s.probes()[:, 2]
    observed = rates[r.STOPS.index(9)]
    assert 0.23809 < observed < 0.23810
    for matrix in [price, np.diag(np.diag(price))]:
        x = expm(-9j * matrix) @ launch
        assert (x.conj() @ h @ x).real < 0.072


def test_delayed_charge_and_signs():
    rho, sv = r.recover(d)
    assert sv[-1] > 0.079
    prepared = np.array([3, -2 + 2j]) / np.sqrt(17)
    assert np.linalg.norm(rho - np.outer(prepared, prepared.conj())) < 1e-7
    h, k = [r.form(row[:4]) for row in d["upper"][:2]]
    a = np.angle(k[0, 1] / h[0, 1])
    n, offset = divmod(d["profile_count"], 4)
    assert (n, offset) == (23, 2)
    u = np.diag([np.exp(-1j * a * n), 1])
    advanced = u @ rho @ u.conj().T
    for name, panel in q["stops"][offset].items():
        metrics = [
            panel["passed"],
            panel["enclosed_thirds"][0],
            panel["enclosed_thirds"][2],
        ]
        for raw, actual in zip(metrics, d["profile"][name], strict=True):
            assert abs(np.trace(r.form(raw) @ advanced) - actual / r.s.UNIT) < 2e-7
