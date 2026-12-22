"""Independent full tensor calculations for the proposed comparisons."""

import json
import numpy as np
import pytest

from . import exchange as ex

ID = np.eye(5)
W = np.eye(25).reshape(5, 5, 25).transpose(1, 0, 2).reshape(25, 25)
V = (np.eye(25) - 1j * W) / np.sqrt(2)
Z = np.diag([1, 1, 1, -1, -1])
SIGMA = np.diag([1 / 6] * 3 + [1 / 4] * 2)
L = np.kron(SIGMA, SIGMA)


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=2e-12)


def test_all_port_identities():
    slopes = []
    for h in ex.c.ports.H:
        a, b = np.kron(h, ID), np.kron(ID, h)
        diff = a - b
        d = 1j * (W @ a - a @ W)
        slopes.append(d)
        close(V.conj().T @ diff @ V, d)
        close(V.conj().T @ a @ V - a, (d - diff) / 2)
        close(W @ d @ W, -d)
        close(d @ d, diff @ diff)
        close(np.trace(L @ d @ d), 59 / 72)
        dx = (L @ d).reshape(5, 5, 5, 5)
        close(np.einsum("ki,ijkl->jl", Z, dx), 0)
        close(np.einsum("lj,ijkl->ik", Z, dx), 0)
        eig, u = np.linalg.eigh(d)
        close(eig, np.repeat([-2, -1, 0, 1, 2], [1, 6, 11, 6, 1]))
        recovered = np.zeros_like(a)
        for s in range(-2, 3):
            rays = u[:, abs(eig - s) < 1e-8]
            p = rays @ rays.conj().T
            close(p @ diff @ p, 0)
            recovered += p @ a @ p
        close(recovered, (a + b) / 2)
    for h, d in zip(ex.c.ports.H, slopes, strict=True):
        for k, e in zip(ex.c.ports.H, slopes, strict=True):
            r = h @ k - k @ h
            close(d @ e - e @ d, np.kron(r, ID) + np.kron(ID, r))


def test_full_release_operators():
    here = ex.run.HERE
    old = json.loads((here / "collision.json").read_bytes())
    archive = json.loads((here / "exchange.json").read_bytes())
    assert archive["collision"] == ex.run.booking.digest(here / "collision.json")
    assert archive["plan"] == ex.run.booking.digest(here / "EXCHANGE_PLAN.md")
    assert archive["active"] == old["active"]
    info, tape, hands, _ = ex.run.receive(ex.c.KEY, 0, here / "phase")
    settings = ex.c.meetings(info, tape, False, include_arms=True)
    ratios, variation, slopes = [], [], []
    for row, record in zip(settings, old["contacts"], strict=True):
        t, j = row["t"], row["release"]
        signs = hands[t - 1, j]
        assert signs.tolist() == record["sign"]
        x, v, port = row["incident"]
        h = ex.c.ports.H[port]
        z = np.kron(x, v)
        a = np.kron(h, ID)
        d = 1j * (W @ a - a @ W)
        slopes.append(np.vdot(z, d @ z).real)
        close(slopes[-1], ex.meter(x, v, h)[0])
        first, last = row["arms"]
        u = np.kron(first[:, 0], last[:, 0])
        w = np.kron(first[:, 1], last[:, 1])
        close(np.vdot(u, w), np.vdot(z, W @ z))
        vectors = [u, w, (u - 1j * w) / np.sqrt(2), (u + 1j * w) / np.sqrt(2)]
        detectors = ex.c.TEST[np.array(j) % 2]
        plus, other = [np.outer(r, r.conj()) for r in detectors]
        effects = [
            np.kron(f, g) for f in (ID - plus, plus) for g in (ID - other, other)
        ]
        q = np.array([[np.vdot(y, f @ y).real for f in effects] for y in vectors])
        close(q, ex.forecasts(row["arms"], detectors))
        k = 2 * int(signs[0] > 0) + int(signs[1] > 0)
        ratios.append(np.log(q[0, k] / q[2:, k]))
        variation.append(abs(q[2] - q[3]).sum() / 2)
    assert len(variation) == archive["pairs"] == archive["tv"]["above"] == 157
    assert min(variation) > ex.c.PAD
    close(np.mean(variation), archive["tv"]["mean"])
    close(np.mean(np.abs(slopes)), archive["predicted_only"]["mean_absolute_slope"])
    for val, key in zip(np.sum(ratios, axis=0), ("positive", "negative"), strict=True):
        table = archive["log_direct_over_" + key]
        assert val == pytest.approx(table["actual"], abs=1e-11)
        assert table["low"] < val < table["high"]


def test_sharp_slope_erases_two_orderings():
    triplet = np.diag([1.0, 1.0, 1.0, 0.0, 0.0])
    for h, p, q in zip(ex.c.ports.H, ex.c.ports.P, ex.c.ports.Q, strict=True):
        # Any unit vector orthogonal to the positive port within its triplet.
        r = triplet - p
        v = r[:, np.argmax(np.diag(r).real)]
        v = v / np.linalg.norm(v)
        u = (p + q) / 2
        t = (np.outer(v, v.conj()) + q) / 2
        gap = np.kron(u, t) - np.kron(t, u)
        a, b = np.kron(h, ID), np.kron(ID, h)
        close(np.trace(a @ gap), 0.5)
        d = 1j * (W @ a - a @ W)
        eig, rays = np.linalg.eigh(d)
        for s in range(-2, 3):
            sel = rays[:, abs(eig - s) < 1e-8]
            close(sel.conj().T @ gap @ sel, 0)
        # The coherent quarter turn without the extra sharp read has
        # a finite transfer whose means on these inputs differ.
        close(np.trace((V.conj().T @ a @ V - a) @ gap), -0.5)
        close(np.trace((a - b) @ gap), 1)
