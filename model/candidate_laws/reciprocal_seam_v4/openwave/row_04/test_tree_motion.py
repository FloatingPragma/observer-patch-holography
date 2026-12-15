"""Changes in terminal local records on complete tree sweeps. See tree_motion.md."""

from itertools import combinations, permutations, product
import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm

HERE = Path(__file__).resolve().parent
LEVEL_ONE = (((1, 2),), ((0, 1),))
LEVEL_FOUR = (((1, 2), (3, 4)), ((0, 1), (2, 3), (4, 5)))


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)


def evolve(x, edges):
    for i, j in edges:
        swapped = x.copy()
        swapped[[i, j]] = x[[j, i]]
        x = (x + 1j * swapped) / (1 + 1j)
    return x


def certify(order):
    n = len(order) + 1
    eye = np.eye(n)
    b = np.stack([eye[i] - eye[j] for i, j in order], axis=1)
    gram = b.T @ b
    gap = np.linalg.eigvalsh(gram)[0]
    degree = max(abs(b).sum(axis=1))
    assert gap >= 2 - 2 * np.cos(np.pi / n) - 1e-14
    lower = np.tril(gram, -1)
    g = (1 - 1j) * np.eye(n - 1) + lower
    u = evolve(eye, order)
    close(g + g.conj().T, gram)
    close(eye - u, b @ np.linalg.solve(g, b.T))
    inverse = np.linalg.solve(gram, b.T)
    k = inverse.T @ g @ inverse
    q = eye - np.ones((n, n)) / n
    close(k @ (eye - u), q)
    close(k + k.conj().T, q)
    assert norm(lower - lower.T, 2) <= 2 * degree - 2 + 1e-12
    limit = np.sqrt(0.25 + (degree / gap) ** 2)
    assert norm(k, 2) <= limit + 1e-12
    close(abs(np.diag(u)) ** 2, 2.0 ** (-abs(b).sum(axis=1)))
    return b, gap, np.sqrt(n - 1) / (n * limit)


def test_inverse_all_orders_and_changing_history():
    trees = [tuple((i, i + 1) for i in range(n - 1)) for n in range(2, 7)]
    trees.extend([((0, 1), (0, 2), (0, 3)), ((0, 1), (0, 2), (0, 3), (1, 4), (1, 5))])
    for tree in trees:
        n = len(tree) + 1
        e = np.ones(n) / np.sqrt(n)
        x = np.eye(n)
        # Each column starts at a different holder. Preserve the preceding history.
        for order in permutations(tree):
            b, gap, c = certify(order)
            y = evolve(x, order)
            close(e @ y, e)
            assert min((abs(b.T @ x) ** 2).sum(axis=0)) >= gap * (1 - 1 / n) - 1e-12
            assert min(norm(y - x, axis=0)) / np.sqrt(n) >= c - 1e-12
            overlap = (x.conj() * y).sum(axis=0)
            assert min(1 - abs(overlap) ** 2) >= c**2 - 1e-12
            x = y


def settings(n):
    return ["Z" * n, "X" * n] + [
        "".join("Y" if i >> bit & 1 else "X" for i in range(n))
        for bit in range((n - 1).bit_length())
    ]


def terminal(x):
    """Separate product measurements, including all signs."""
    n = len(x)
    signs = np.array(list(product((1, -1), repeat=n)))
    record = {}
    for axes in settings(n):
        if axes == "Z" * n:
            record[axes] = (
                (signs == -1) @ abs(x) ** 2 * ((signs == -1).sum(axis=1) == 1)
            )
        else:
            phase = np.array([-1j if axis == "Y" else 1 for axis in axes])
            record[axes] = abs(signs @ (phase * x)) ** 2 / (2**n)
        close(record[axes].sum(), 1)
    return record


def read(record):
    n = len(next(iter(record)))
    signs = np.array(list(product((1, -1), repeat=n)))
    r = np.diag(np.array(record["Z" * n])[2 ** np.arange(n - 1, -1, -1)]).astype(
        complex
    )
    close(np.trace(r), 1)
    for i, j in combinations(range(n), 2):
        axes = next(s for s in record if s[i] != s[j])
        parity = signs[:, i] * signs[:, j]
        xy = (record[axes] @ parity) * (1 if axes[i] == "X" else -1)
        r[i, j] = (record["X" * n] @ parity - 1j * xy) / 2
        r[j, i] = r[i, j].conjugate()
    return r


def test_level_one_terminal_reports_and_level_four_impulses():
    local = json.loads((HERE / "local.json").read_text())
    assert local["owners"] == [0, 16, 12]
    x = np.eye(3)[:, 0]
    rows = {row["count"]: row["settings"] for row in local["rows"]}
    for t in range(max(rows) + 1):
        if t in rows:
            close(read(rows[t]), read(terminal(x)))
        x = evolve(x, LEVEL_ONE[t % 2])
    ruler = json.loads((HERE.parent / "row_26" / "pair_ruler.json").read_text())
    assert ruler["chart"]["holders"] == [288, 291, 290, 481, 483, 480]
    impulses = (
        np.array(ruler["impulse_real"]) + 1j * np.array(ruler["impulse_imag"])
    ) / ruler["amplitude_denominator"]
    x = np.eye(6)
    for t, measured in enumerate(impulses):
        close(measured, x)
        for launch in x.T:
            close(read(terminal(launch)), np.outer(launch, launch.conj()))
        x = evolve(x, LEVEL_FOUR[t % 2])


def test_every_background_and_private_colour_in_full_three_colour_space():
    for n, layers in [(3, LEVEL_ONE), (6, LEVEL_FOUR)]:
        words = np.arange(3**n).reshape((3,) * n)
        for base, marker in permutations(range(3), 2):
            indices = base * (3**n - 1) // 2 + (marker - base) * 3 ** np.arange(
                n - 1, -1, -1
            )
            amplitudes = np.zeros((3**n, n), complex)
            amplitudes[indices] = np.eye(n)
            x = np.eye(n)
            for edges in (*layers, *reversed(layers)):
                for i, j in edges:
                    swapped = amplitudes[words.swapaxes(i, j).ravel()]
                    amplitudes = (amplitudes + 1j * swapped) / (1 + 1j)
                x = evolve(x, edges)
                close(amplitudes[indices], x)
                close((abs(amplitudes) ** 2).sum(axis=0), 1)


def test_controls_and_changed_order():
    order = LEVEL_ONE[0] + LEVEL_ONE[1]
    e = np.ones(3) / np.sqrt(3)
    q = np.eye(3) - np.outer(e, e)
    u = evolve(np.eye(3), order)
    for r in (read(terminal(e)), np.eye(3) / 3):
        close(u @ r @ u.conj().T, r)
        close(q @ r @ e, 0)
    x = u[:, 0]
    r = read(terminal(x))
    close(np.trace(r @ r), 1)
    close(q @ (read(terminal(x)) - r) @ e, 0)  # Frozen at this stop.
    contrasts = []
    for edges in (order, order[::-1]):
        y = evolve(x, edges)
        s = read(terminal(y))
        close(q @ (s - r) @ e, (y - x) / np.sqrt(3))
        contrasts.append((1 - np.trace(r @ s).real) / 2)
    close(contrasts, [1 / 4, 3 / 8])
