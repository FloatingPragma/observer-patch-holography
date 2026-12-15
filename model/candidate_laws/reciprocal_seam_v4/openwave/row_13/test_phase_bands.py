"""Independent interval support, overlap, and all-input discrimination controls."""

from fractions import Fraction as Q
from hashlib import sha256
import json

import numpy as np
from scipy.linalg import expm

from . import phase_bands as b

D = json.loads(b.OUT.read_bytes())


def matrices(side):
    return np.asarray(D[side]["input_real_imag"]) @ np.array([1, 1j]) / D["unit"]


def test_two_fresh_places():
    # Keep both new vacancies. Any omitted farther excursion cannot return.
    _, slots = b.old.chart()
    t = b.pair.t
    for side, p in zip("NP", [b.pair.N_PHASE, b.pair.P_PHASE], strict=True):
        assert D["inputs"][p.name] == sha256(p.read_bytes()).hexdigest()
        _, x = b.pair.lines(side, json.loads(p.read_bytes()))
        g, _ = t.f.panel(side)
        d, ids = t.extension(g, side)
        v = np.zeros((len(d[0]), 5, 2), complex)
        v[ids] = x
        turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in g.signs]
        gates = [t.m.gate(k, d, turns) for k in range(11)]
        phase = np.exp(-1j * ((d[3] ** 2).sum(1) - 18 * (side == "P")) / 108)[
            :, None, None
        ]
        for h in matrices(side):
            for j in range(1, 8):
                v *= phase
                for i in np.flatnonzero(slots[-11:] == j):
                    gates[i](v)
            assert (
                np.max(abs(x.reshape(-1, 2).conj().T @ v[ids].reshape(-1, 2) - h))
                < 1e-9
            )


def test_isolated_returns_and_work():
    archive = b.OUT.with_name("front_gap.json")
    assert D["inputs"][archive.name] == sha256(archive.read_bytes()).hexdigest()
    data, slots = b.old.chart()
    assert D["manifest"] == data["manifest"]
    for side in "NP":
        row = b.certify(side, slots)
        assert row.items() <= D[side].items()
        assert min(row["guards"]) >= 22 and min(row["gaps"]) >= 24
        a, c = row["electric_numerators"]
        if side == "N":
            assert Q(a, 108) - Q(".928") > Q("8.95") + Q(".02")
        else:
            assert Q(446 * 9 - c, 108) - 9 * Q(355, 226) > Q("9.15") + Q(".02")
        picks = row["sites"]
        assert len(picks[2]) + len(picks[5]) * (side == "P") == 2 * (
            1 + int(side == "P")
        )
        assert len(picks[2]) * len(picks[5]) == 2 + int(side == "P")
        # Independent dense Hamiltonian on each complete single-rank cone.
        blocks = [np.ones((4, 4), complex) for _ in range(4)]
        for i, (jump, sites) in enumerate(zip(row["jump"], picks, strict=True)):
            grid = np.arange(min(sites) - 16, max(sites) + 17)
            layers = []
            for step in range(1, 8):
                h = np.diag(-grid * jump / 108)
                for j in np.flatnonzero(slots[grid[:-1]] == step):
                    h[j : j + 2, j : j + 2] += np.pi / 4 * np.array([[1, -1], [-1, 1]])
                layers.append(expm(-1j * h))
            v = np.eye(len(grid))[:, np.array(sites) - grid[0]]
            if i in (0, 1, 3):
                v = (
                    v
                    @ np.sqrt(
                        np.array(row["rank_1_2_4_weights"][[0, 1, 3].index(i)])
                        / D["unit"]
                    )[:, None]
                )
            elif i != 6:
                v = v.sum(1, keepdims=True) / np.sqrt(len(sites))
            initial = v.copy()
            for m in blocks:
                for u in layers:
                    v = u @ v
                    assert np.max(abs(v[[0, -1]])) < 1e-13
                m *= initial.conj().T @ v
        assert max(np.linalg.norm(m) for m in blocks[:3]) < 1e-9
        assert np.linalg.norm(blocks[3], 2) < 0.005


def test_matched_fringe_and_all_ages():
    z = (8 + 15j) / 17
    prior = json.loads(b.OUT.with_name("free_return.json").read_text())
    for side, bottom, cap in [("N", 369, 990), ("P", 309, 998)]:
        a, d = matrices(side)
        assert np.linalg.norm(a, 2) + 0.002 < 0.69
        probes = b.pair.t.f.cuts.s.probes()
        hits = (1 - np.diag(probes.conj().T @ a @ probes).real) / 2
        np.testing.assert_allclose(
            hits, np.array(prior["hits"][side]) / prior["unit"], atol=1e-9, rtol=0
        )
        # Dilation, with signed reversal retaining the same support.
        u, s, vh = np.linalg.svd(np.sqrt(2) * a)
        h = np.diag(np.sqrt(1 - s * s))
        c = np.sqrt(2) * a
        v = np.block([[c, u @ h @ u.conj().T], [vh.conj().T @ h @ vh, -c.conj().T]])
        np.testing.assert_allclose(v.conj().T @ v, np.eye(4), atol=1e-13, rtol=0)
        shift = np.kron(np.diag(np.ones(2), -1), np.eye(4))
        for sign in (1, -1):
            y = np.vstack(
                (sign * v / 2, np.eye(4) / np.sqrt(2), sign * v.conj().T / 2)
            )[:, :2]
            np.testing.assert_allclose(y.conj().T @ y, np.eye(2), atol=1e-13, rtol=0)
            np.testing.assert_allclose(
                y.conj().T @ shift @ y, sign * a, atol=1e-13, rtol=0
            )
        H = -(z * a + z * z * d) / 2
        assert np.linalg.eigvalsh((H + H.conj().T) / 2)[0] > bottom / 1000 + 0.0008
        # All inputs, using score effect (I+H)*16/25.
        p = (1 + Q(bottom, 1000)) * Q(16, 25)
        q = (1 + Q(".25125")) * Q(16, 25)
        r = Q(cap, 1000) - Q(".0001") - p * q - (1 - p) * (1 - q)
        assert p > q and r > 0 and r**2 > 4 * p * q * (1 - p) * (1 - q)
