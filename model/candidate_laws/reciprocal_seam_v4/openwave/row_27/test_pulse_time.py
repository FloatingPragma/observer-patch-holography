"""Check the operator identities, independent propagation and counterexamples."""

import json

import numpy as np

from . import pulse_time as lab
from .test_remote_work import chart


def check(pair):
    assert np.linalg.eigvalsh(pair).min() > 0.008
    assert np.max(abs(np.trace(pair, axis1=1, axis2=2) - 1)) < 1e-11


def test_minimum_within_one_pulse_family():
    r = lab.Receiver()
    for arg, rank, gap in zip(lab.SETTINGS, [131, 133], [0.093, 0.071], strict=True):
        cut = r.early(*arg)
        s = np.linalg.svd(lab.vector(cut), compute_uv=False)
        assert (s > 1e-10).sum() == rank
        assert s[rank - 1] > 0.01
        pair = lab.residual(r.target[4], cut, 0.9)
        check(pair)
        assert abs(np.diff(lab.read(cut, pair), axis=0)).max() < 1e-11
        assert -np.diff(lab.read(r.target[4], pair)[:, 0]).item() > gap
        # Intermediate angles and joint diagonal phases on the shorter menu.
        for i in range(arg[0] - 1):
            for j in range(arg[0] - 1 - i):
                for k in arg[1]:
                    phi = 0.271 * r.mark[k]
                    if rank == 131:
                        phi += 1.15 * r.mark[4] - 0.851 * r.mark[1]
                    pulse = np.diag(np.exp(1j * phi.diagonal()))
                    u = r.u[3 * j + 2] @ pulse @ r.u[3 * i]
                    readings = lab.read(lab.pull(u, r.b), pair)
                    assert np.max(abs(readings[0] - readings[1])) < 1e-11


def test_decode_every_input():
    lab.verify()
    r = lab.Receiver()
    data = json.loads(lab.OUT.read_text())
    for arg, ref, limit, minimum in zip(
        lab.SETTINGS, data["versions"], (399, 76), (0.0091, 0.0432), strict=True
    ):
        a = lab.vector(r.design(*arg))
        y = lab.vector(r.target)
        s = np.linalg.svd(a, compute_uv=False)
        assert s[143] > minimum and s[144] < 1e-12
        d = y @ np.linalg.pinv(a, rcond=1e-12)
        assert np.linalg.norm(d @ a - y) < 1e-10
        assert abs(d[:, 1:]).sum(axis=1).max() < limit
        raw = np.c_[np.ones(2), np.array(ref["receiver"]) / lab.UNIT]
        assert np.max(abs(raw @ d.T - np.array(data["target"]) / lab.UNIT)) < 2e-8


def test_unpulsed_coincidence_and_direct_forecast():
    r = lab.Receiver()
    pair = r.challenge()
    check(pair)
    words, h, t = chart()
    data = json.loads(lab.OUT.read_text())

    # Independent direct evolution from the swaps and electric reading.
    def step(v, i):
        g = t[i % 3]
        return g @ v @ g.conj().T

    v = pair
    visits = []
    for i in range(18):
        assert np.max(abs((v[0] - v[1]).diagonal())) < 1e-11
        if i < 3:
            visits.append(np.trace(h[i] @ v, axis1=1, axis2=2).real)
        v = step(v, i)
    visits = np.array(visits).T
    expected = np.array(data["target"]) / lab.UNIT
    assert np.max(abs(visits - expected[:, :3])) < 1e-10
    assert abs(np.diff(visits.mean(1)).item()) < 1e-11
    assert np.max(abs(np.diff(lab.read(r.proj, pair), axis=0))) < 1e-11
    assert expected[0, 3] > 0.3089 and expected[1, 3] < -0.3089

    def terminal(i, j, k, sign):
        v = pair
        for n in range(3 * i):
            v = step(v, n)
        phase = np.diag(np.where(words[:, 2] == k, 1j * sign, 1))
        v = phase @ v @ phase.conj().T
        for n in range(3 * j + 2):
            v = step(v, n)
        weights = np.diagonal(v, axis1=1, axis2=2).real
        return weights @ np.array([words[:, 3] == a for a in (1, 4)]).T

    for ref in data["versions"]:
        n = (ref["counts"] + 1) // 3
        direct = np.hstack(
            [
                terminal(i, j, k, s)
                for i in range(n)
                for j in range(n - i)
                for k in ref["labels"]
                for s in (-1, 1)
            ]
        )
        assert np.max(abs(direct - np.array(ref["receiver"]) / lab.UNIT)) < 1e-10
    assert np.max(abs(terminal(0, 6, 4, 1) - expected[:, -2:])) < 1e-10
