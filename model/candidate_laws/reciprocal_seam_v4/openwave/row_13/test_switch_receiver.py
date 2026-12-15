"""Checks for an independent terminal work statistic and a coherent supply."""

from hashlib import sha256
from itertools import pairwise, product
import json
from math import cos, pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import switch_receiver as r

DATA = json.loads(r.OUT.read_bytes())
SOURCE = Path(r.m.__file__).with_suffix(".json")
BASE = json.loads(SOURCE.read_bytes())


def test_terminal_payments():
    for d, entering in product(range(37), [False, True]):
        a, p = r.levels(d / 216, not entering)
        b, q = r.levels(d / 216, entering)
        _, v, loss, tally = r.meter(d, entering)
        w = v.reshape(6, 4)
        np.testing.assert_allclose(w.T @ w, np.eye(4), rtol=0, atol=1e-14)
        incoming = (a[:, None] + a[None, :] + b.sum()).ravel()
        outgoing = np.tile(b.sum() + np.array([2 * a[0], a.sum(), 2 * a[1]]), 2)
        assert np.max(abs(w * incoming - outgoing[:, None] * w)) < 1e-14
        hi = p @ np.diag(a) @ p.T
        hf = q @ np.diag(b) @ q.T
        maps = []
        for sign in (1, -1):
            k = w @ np.kron(p.T, np.array([[1], [sign]]) / np.sqrt(2))
            maps.append(k.T @ np.diag(loss.ravel()) @ k)
            if sign == 1:
                assert np.max(abs(k.T @ np.diag(tally.ravel()) @ k - (hf - hi))) < 1e-14
        assert np.max(abs((3 * maps[0] - maps[1]) / 2 - (hf - hi))) < 1e-14


def test_replay():
    assert DATA["matched_receiver_sha256"] == sha256(SOURCE.read_bytes()).hexdigest()

    def compare(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                compare(a[k], b[k])
        elif isinstance(a, list) and isinstance(a[0], (dict, list)):
            for u, v in zip(a, b, strict=True):
                compare(u, v)
        elif isinstance(a, list):
            np.testing.assert_allclose(a, b, rtol=0, atol=10)
        else:
            assert a == b

    compare(r.read(), DATA)


def steps(row):
    changes = []
    for j, (old, new) in enumerate(pairwise(r.LAYERS)):
        x = 0
        for k in old + new:
            value = 8 * (np.array(row["stops"][j][str(k)]) / DATA["unit"] - 0.5)
            odd = np.array(row["odd"][j][str(k)]) / DATA["unit"]
            np.testing.assert_allclose(
                value[0, 1], (1 if k in new else -1) * pi / 2 * odd, rtol=0, atol=1e-11
            )
            np.testing.assert_allclose(
                value[0, 1], (3 * value[0, 0] - value[1, 0]) / 2, rtol=0, atol=2e-11
            )
            x = x + value
        changes.append(x)
    return np.asarray(changes)


def least(v):
    m = (v[0] + v[1]) / 2
    return m - np.linalg.norm(v[[0, 2, 3]] - m)


def test_switch_contrasts():
    # Compare every separate debit to the active prices with all writes.
    sparse = ((0, "8"), (2, "7"), (3, "7"), (3, "8"))
    for side in "NP":
        table = DATA[side]
        for label in ("whole", "plus", "minus"):
            x = table[label]
            y = table["blank"]
            change = steps(x) - steps(y)
            net = change.sum(0)
            few = sum(
                8
                * (np.array(x["stops"][j][k]) - np.array(y["stops"][j][k]))
                / DATA["unit"]
                for j, k in sparse
            )
            assert abs(net[0, 1] - few[0, 1]).max() < 2e-10
            assert abs(change[1]).max() < 2e-10
            deltas = [
                (np.array(b) - np.array(a)) / BASE["unit"]
                for a, b in BASE[side][label]["visits"]
            ]
            gain = np.array([d[0] + pi / 2 * d[1:].sum(0) for d in deltas])
            np.testing.assert_allclose(
                change[:, 0, 1], np.diff(gain, axis=0), rtol=0, atol=1e-8
            )
            assert abs(net[0, 1] + gain[0] - gain[-1]).max() < 1e-8
            if label == "whole":
                assert least(gain[-1]) > (0.198 if side == "N" else 0.175)
                assert least(net[0, 1]) > (0.088 if side == "N" else -0.013)
                if side == "P":
                    assert (
                        least(net[0, 1]) < -0.012
                        and net[0, 1, 0] > 0.115
                        and net[0, 0, 0] < -0.026
                    )
            if label == "plus":
                assert (
                    gain[0, 0] < -0.0036
                    and net[0, 1, 0] > 0.011
                    and gain[-1, 0] > 0.007
                )
            if label == "minus":
                assert (
                    gain[0, 0] > 0.016
                    and net[0, 1, 0] < -0.0022
                    and gain[-1, 0] > 0.012
                )


def test_coherent_store():
    # Direct finite bank at one detuned link. Fresh data at each of nine
    # steps. No tracing or preparing the bank between changes.
    length = 7
    amp = np.zeros(length + 4)
    amp[2:-2] = np.sqrt(2 / (length + 1)) * np.sin(
        np.arange(1, length + 1) * pi / (length + 1)
    )
    bank = np.einsum("i,j,k,l->ijkl", amp, amp, amp, amp)
    prices, axes = zip(*(r.levels(8 / 216, b) for b in [0, 1]), strict=True)
    value = np.concatenate(prices) + 5 / 108
    meter = np.tensordot(value, np.indices(bank.shape), axes=1)
    x = np.array([1, 1j]) / np.sqrt(2)
    sample = x[:, None, None, None, None] * bank
    ref = np.trace(np.diag(prices[0]) @ np.outer(x, x.conj())).real

    def move(sample, active, direction):
        w = axes[active]
        paths = np.einsum("ji,j...->i...", w, sample)
        for i in range(2):
            axis = 2 * active + i
            assert (
                abs(np.take(paths[i], -1 if direction > 0 else 0, axis=axis)).max()
                < 1e-13
            )
            paths[i] = np.roll(paths[i], direction, axis=axis)
        return np.einsum("ji,i...->j...", w, paths)

    h = [q @ np.diag(e) @ q.T for e, q in zip(prices, axes, strict=True)]
    c = cos(pi / (length + 1))
    rho = c * c * np.outer(x, x.conj()) + (1 - c * c) * np.eye(2) / 2
    for step in range(9):
        i = step % 2
        u = expm(-1j * h[i])
        sample = np.einsum("ij,j...->i...", u, sample)
        rho = u @ rho @ u.conj().T
        sample = move(move(sample, i, 1), 1 - i, -1)
        loss = np.sum(meter * (bank**2 - (abs(sample) ** 2).sum(0)))
        assert abs(loss - np.trace(h[1 - i] @ rho).real + ref) < 1e-12
    assert 16 * (1 - cos(pi / 1024) ** 18) < 0.00136
