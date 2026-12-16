"""Check all 255 cuts, the weak-letter detector and the next actual contact."""

from itertools import combinations, product
import json

import numpy as np
from scipy.linalg import expm

from . import packed_nine as nine, packed_phase as native
from ..row_26.one_visit import bases


def close(a, b):
    np.testing.assert_allclose(a, b, atol=1e-10, rtol=0)


def determinant_bases():
    d = np.zeros((3, 3, 3))
    d[0, 1, 2] = d[1, 2, 0] = d[2, 0, 1] = 1
    d -= d.transpose(1, 0, 2).copy()
    initial = np.tensordot(d, d, axes=0) / 6
    ids, expressions, all_dets = [], [], []
    for i, j in combinations(range(1, 6), 2):
        order = [0, i, j]
        order.extend(k for k in range(6) if k not in order)
        candidate = initial.transpose(np.argsort(order)).ravel()
        all_dets.append(candidate)
        if np.linalg.matrix_rank(expressions + [candidate]) > len(expressions):
            expressions.append(candidate)
            ids.append((i, j))
    assert len(ids) == 5
    return ids, np.array(expressions), np.array(all_dets)


def test_price_and_all_bipartitions():
    saved = json.loads(nine.OUT.read_bytes())
    assert saved == nine.receipt()
    _, basis, all_dets = determinant_bases()
    for line in saved["data"].values():
        b = {k: v / saved["scale"] for k, v in line["readings"].items()}
        coeff = np.array(line["columns"]) @ [1, 1j] / saved["scale"]
        y = coeff.T @ basis
        close(np.linalg.norm(y) ** 2, b["hit"])
        y /= np.linalg.norm(y)
        close(
            np.linalg.norm(y @ all_dets.T, axis=0) ** 2,
            np.array(line["determinant_weight"]) / saved["scale"],
        )
        # Include all cuts splitting both weak addresses and positive colours.
        a = y.reshape((2,) * 3 + (3,) * 6)
        largest = []
        for length in range(1, 5):
            for subset in combinations(range(9), length):
                indices = list(subset) + [i for i in range(9) if i not in subset]
                z = a.transpose(indices).reshape(
                    np.prod([a.shape[i] for i in subset]), -1
                )
                largest.append(np.linalg.eigvalsh(z @ z.conj().T)[-1])
        assert len(largest) == 255 and 0.985 < max(largest) < 0.987
        weights = np.linalg.svd(y, compute_uv=False) ** 2
        close(np.sum(weights**3), b["product_fidelity"])
        close(sum(np.linalg.norm(y[j::4]) ** 4 for j in range(4)), b["copied_fidelity"])
        perm = np.arange(8)
        sw = y.reshape(8, 3, 3, 3, 3, 3, 3).swapaxes(4, 5).reshape(y.shape)
        close(np.vdot(y, sw[perm ^ 4]), b["joint_sign"])
        close(np.vdot(y, sw) * np.vdot(y, y[perm ^ 4]), b["independent_sign"])
        assert b["joint_sign"] - b["independent_sign"] > 0.30
        # Only two B signs see the copy. Trace the pointer explicitly.
        assert set(saved["guide"]["layers"][1]) == {1, 3, 7, 9}

        def energy(part):
            return np.pi / 4 * np.vdot(part, 2 * part - part[perm ^ 1] - part[perm ^ 2])

        copied = sum(energy(y * (perm % 4 == k)[:, None]) for k in range(4))
        close((copied - energy(y)) * b["hit"], b["copy_gain_per_launch"])


def test_forward_from_registered_turns():
    saved = json.loads(nine.OUT.read_bytes())
    ids, _, _ = determinant_bases()
    for side, line in saved["data"].items():
        data, signs, x = native.prepare(side)
        words, stride, codes, cuts = data
        a = x[:, :, 1:2].copy()
        turns = [(np.eye(5) + 1j * s) / (1 + 1j) for s in signs]
        gates = [native.motion.gate(k, data, turns) for k in range(11)]
        phase = np.exp(-1j * (cuts[:, :-1] ** 2).sum(1) / 108)[:, None, None]
        plan = saved["guide"]["layers"]
        for layer in plan * 2 + plan[:1]:
            a *= phase
            for k in layer:
                gates[k](a)
        rows = []
        seats = (4, 5, 5) if side == "N" else (5, 4, 4)
        for i, j, k in product([0, 1], repeat=3):
            word = np.zeros(12, int)
            word[[0, 1, 4, 5, 6, 11]] = 1
            word[[2 + i, 7 + j, 9 + k]] = seats
            row = codes.searchsorted(word @ stride)
            assert np.array_equal(words[row], word)
            rows.append(row)
        _, det = native.escape.projection()
        frame = []
        for i, j in ids:
            f = det.copy()
            for k in (*range(2, j), *range(1, i)):
                f = signs[k] @ f
            frame.append(f)
        coeff = np.array(line["columns"]) @ [1, 1j] / saved["scale"]
        close(a[rows, :, 0], coeff.T @ frame)


def test_local_readout_identity():
    # Dual reconstruction on every matrix unit, including imaginary coherence.
    def check(settings, dimension):
        for i, j in product(range(dimension), repeat=2):
            out = sum(effect[j, i] * dual for effect, dual in settings)
            close(out, np.outer(np.eye(dimension)[i], np.eye(dimension)[j]))

    rays = [np.outer(u, u.conj()) for b in bases() for u in b.T]
    check([(ray / 4, 4 * ray - np.eye(3)) for ray in rays], 3)
    eye = np.eye(2)
    z = np.diag([1, -1])
    x = eye[::-1]
    y = np.array([[0, -1j], [1j, 0]])
    for e, f in [(2, 2), (2, 5), (-1, 2), (-4, -1), (-1, -1)]:
        g = np.pi / 4
        h = np.diag([e**2, f**2]) / 108 + g * (eye - x)
        u = expm(-1j * h)
        t = u.conj().T @ z @ u
        delta = (e**2 - f**2) / 216
        w = np.hypot(g, delta)
        s = np.sin(w) / w
        a, b, c = 1 - 2 * g**2 * s**2, -2 * g * delta * s**2, -2 * g * s * np.cos(w)
        close(t, a * z + b * x + c * y)
        assert abs(c) > 0.99
        operators = [(z, z - a * y / c), (x, x - b * y / c), (t, y / c)]
        check(
            [
                ((eye + v * m) / 6, (eye + 3 * v * d) / 2)
                for m, d in operators
                for v in (-1, 1)
            ],
            2,
        )
