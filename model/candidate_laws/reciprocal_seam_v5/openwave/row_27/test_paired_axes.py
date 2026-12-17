"""Check the physical rotations, one-copy blindness and pair predictions."""

import json

import numpy as np

from . import paired_axes as m

LINKS = tuple((m.P.HOMES.index(i), m.P.HOMES.index(j)) for i, j in m.P.EDGES)
V = np.array([[0, 0, 0], [0.5, 0.5, 0], [-0.5, -0.5, 0]])


def turns(x, y, word):
    # Exact Gaussian numerators with denominator 2 per turn.
    for k in word:
        i, j = LINKS[k]
        perm = np.arange(8)
        perm[[i, j]] = [j, i]
        a, b = x + y, x - y
        x, y = a + b[perm], a[perm] - b
    return x, y


def test_actual_axes_and_blindness():
    proj, active, off = m.channel()
    assert np.linalg.norm(off[proj == 3]) < 1e-13
    h = active @ m.P.BASIS
    for result, diag in ((1, [1 / 8] * 4), (2, [5 / 8] * 4), (3, [0, 0, 0, 1 / 8])):
        f = h[proj == result]
        np.testing.assert_allclose(f.conj().T @ f, np.diag(diag), atol=1e-13, rtol=0)
    x0 = np.zeros((8, 3), dtype=object)
    for k in range(3):
        x0[2 * k, k] = 1
        x0[2 * k + 1, k] = 1 if k == 2 else -1
    src = []
    for name in m.PROGRAMS:
        word = m.probe.radii.BALANCED[name]
        src.append(turns(x0, 0 * x0, (*word, 0, 2, 4, 6)))
    x, y = (np.hstack(r) for r in zip(*src, strict=True))
    gram = np.zeros((2, 3, 4, 4), dtype=object)
    den = 1 << (2 * (58 + 156))
    one = m.laws()
    for z, (j, k) in enumerate(m.AXES):
        for bit in (0, 1):
            rot = m.rotation(j, k, bit)
            assert len(rot) == 156
            a, b = turns(x, y, rot)
            assert np.all(a[:, 2::3] == x[:, 2::3] * (1 << 156))
            assert np.all(b[:, 2::3] == y[:, 2::3] * (1 << 156))
            assert np.all(a[6:, 2::3] == 0) and np.all(b[6:, 2::3] == 0)
            # The complete rotation acts only on odd pairs.
            gate = m.probe.radii.phase.raw(rot) * np.exp(1j * len(rot) * 2 / 108)
            basis = m.P.BASIS
            np.testing.assert_allclose(
                gate @ abs(basis), abs(basis), atol=1e-12, rtol=0
            )
            high = basis.T @ gate @ basis
            axis = np.diag([1, 1, -1, -1])
            signs = np.array([-1, -1, 1, 1, 1, -1])
            expected = (
                np.kron(m.P.sky.PAULI[(0, 1, 0, 1, 2, 2)[z]], np.eye(2)) * signs[z]
            )
            np.testing.assert_allclose(
                high.conj().T @ axis @ high, expected, atol=1e-12, rtol=0
            )
            spin = np.vstack(
                (np.eye(3)[:2] * -1, np.eye(3)[:2], np.eye(3)[2], -np.eye(3)[2])
            )[z]
            for r in range(3):
                cols = slice(3 * r, 3 * r + 2)
                value = sum((a[6, cols] ** 2 + b[6, cols] ** 2).tolist())
                assert 2 * value == int(2 * (1 - spin @ V[r])) * (den // 2)
                est = (1 - spin @ V[r]) / 32
                assert abs(one[z, bit, r, :2, 3].mean() - est) < 1e-13
                c, d = a[::2, cols], b[::2, cols]
                assert np.array_equal(c, -a[1::2, cols]) and np.array_equal(
                    d, -b[1::2, cols]
                )
                gram[0, r] += c @ c.T + d @ d.T
                gram[1, r] += d @ c.T - c @ d.T
    assert np.all(gram[0] == np.eye(4, dtype=object) * (6 * den))
    assert np.all(gram[1] == 0)


def test_fair_input_control():
    # Reusing just the first active label fakes a radius even at the centre.
    double = m.laws()[:, :, 0, 0, 3].mean(axis=1)
    assert abs(3 * np.var(double) / np.mean(double) ** 2 - 1) < 1e-12
    # A private low-bit exchange with probability 1/2 removes this bias.
    swap = m.P.move(0, 1) + m.P.move(2, 3)
    switch = m.probe.radii.phase.raw(swap + (2, 6) * 2 + swap * 3)
    proj, link, _ = m.channel()
    for z, (j, k) in enumerate(m.AXES):
        rot = m.probe.radii.phase.raw(m.rotation(j, k, 0))
        v = m.inputs()
        rates = []
        for a in (v, switch @ v):
            out = link[proj == 3] @ rot @ a
            rates.append((abs(out) ** 2).sum(axis=0))
        fixed = np.mean(rates, axis=0).reshape(3, 3)
        np.testing.assert_allclose(fixed[:, 0], fixed[:, 1], atol=1e-13, rtol=0)
        np.testing.assert_allclose(
            fixed[:, 0], m.laws()[z, 0, :, :2, 3].mean(axis=1), atol=1e-13, rtol=0
        )


def test_paired_rates():
    data = json.loads(m.OUT.read_bytes())
    assert m.report() == data
    for row in data["banks"]:
        i, j = [m.PROGRAMS.index(k) for k in row["programs"]]
        expected = V[i] @ V[j] if row["shared"] else 0
        lo, hi = row["interval"]
        assert lo < expected < hi and max(abs(lo - expected), abs(hi - expected)) < 0.2
        assert np.sum(row["hits"]) == m.N
