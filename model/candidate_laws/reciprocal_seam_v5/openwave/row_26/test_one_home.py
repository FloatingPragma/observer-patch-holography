"""Exact observability and ambiguous release calculations behind U's one-bit survey."""

import json

import numpy as np

from . import one_home as m
from .test_ray_transport import BASIS, INDEX, STEPS, initial, lookup, rank_mod, swap

PRIME = 1009


def measure(x, y):
    a = x.T @ x + y.T @ y
    b = x.T @ y - y.T @ x
    i, j = np.triu_indices(len(a), 1)
    return np.r_[a.diagonal(), a[i, j], b[i, j]] % PRIME


def modular(broad):
    # Use the unnormalized delivery coordinates, never the QR basis.
    if broad:
        x = np.zeros((45, 16), dtype=int)
        for j in range(16):
            x[lookup(j // 2, 8 + j % 2), j] = 1
        y = x.copy() * 0
    else:
        x, y = (initial()[:, :, INDEX] % PRIME).astype(int)
    trace = measure(x, y)
    occ = [k for k, pair in enumerate(BASIS) if 6 in pair]
    rows = []
    moves = [swap(k) for layer in STEPS for k in layer]
    for _ in range(255 if broad else m.STOPS + m.AGES - 1):
        for s in moves:
            dx, dy = x - x[s], y - y[s]
            x = (2 * x - dx + dy) * 505 % PRIME
            y = (2 * y - dx - dy) * 505 % PRIME
        rows.append(measure(x[occ], y[occ]))
    return trace, np.array(rows)


def test_binary_setting_minimum_and_delay_ranks():
    for broad in (True, False):
        trace, e = modular(broad)
        n = 256 if broad else 100
        assert rank_mod(np.vstack((trace, e[: n - 1])), PRIME) == n
        if broad:
            continue
        for i in range(8):
            for j in range(i + 1, 8):
                pair = np.c_[e[i : i + m.STOPS], e[j : j + m.STOPS]]
                assert rank_mod(pair, PRIME) == 200 - int(j == i + 1)


def test_exact_one_list_confusion():
    # Unnormalized older = (D-iZ)Y. One list maps it into
    # (D+iB+X-iZ)(H-iY) up to scale. Include all layers.
    old = np.zeros(45, dtype=complex)
    old[lookup(0, 9)] = 1
    old[lookup(5, 9)] = -1j
    young = np.zeros_like(old)
    for i, a in enumerate((1, 1j, 0, 0, 1, -1j)):
        young[lookup(i, 8)] = a
        young[lookup(i, 9)] = -1j * a
    x = old.copy()
    for layer in STEPS:
        for j in layer:
            x = (1 - 1j) * x + (1 + 1j) * x[swap(j)]
    assert x[lookup(0, 8)] and np.array_equal(x, x[lookup(0, 8)] * young)
    # Both are in the five-column delivery support over the Gaussian rationals.
    a, b = initial()
    assert not any(value % (2**54) for value in np.r_[a.ravel(), b.ravel()])
    trials = np.asarray(a[:, INDEX] + 1j * b[:, INDEX], complex) / 2**58
    for side, v in enumerate((young, old)):
        coeff = np.rint(np.linalg.lstsq(trials, v, rcond=None)[0] * 48)
        assert np.array_equal(trials @ coeff, 48 * v)
        order = [lookup(*np.nonzero(mask)[0]) for mask in m.P.hardware()[0]]
        assert np.allclose(
            m.launch() @ m.ambiguity()[side], v[order] / np.linalg.norm(v)
        )
        assert abs(np.vdot(m.ambiguity()[side], m.ambiguity()[side]) - 1) < 1e-12


def test_independent_occupancies_and_margins():
    stored = json.loads(m.OUT.read_bytes())
    reg = m.P.prepare()
    assert stored["homes"] == list(m.P.HOMES)
    assert all(stored[k] == reg[k] for k in ("manifest", "extract"))
    assert (stored["seed"], stored["trials"]) == (m.SEED, m.N)
    assert (stored["stops"], stored["held"]) == (230, 8)
    data = stored["banks"]
    assert sorted(r["hidden"] for r in data) == list(range(m.AGES))
    methods = dict(m.joint.ensembles())
    predictions = []
    for row in data:
        counts = np.array(row["u_counts"])
        assert (counts >= 0).all() and (counts <= m.N).all()
        age, margin, pred = m.decode(counts)
        assert age == row["inferred"] == row["hidden"]
        assert margin > 0.86 and abs(margin - row["min_margin"]) < 1e-8
        y = np.array(row["t_counts"]) / m.N
        assert y.shape == (8,) and ((y >= 0) & (y <= 1)).all()
        law = np.einsum("sl,npsl->np", methods[row["prepared"]], m.sources()[age:])
        assert np.max(abs(law[:230, 0] - counts / m.N)) < 0.00016
        assert np.max(abs(law[230:238, 1] - y)) < 0.00016
        err = max(abs(pred - y))
        assert err < 0.000095 and abs(err - row["max_held_error"]) < 1e-9
        bound = max(m.score(np.r_[x, -1]) for x in m.weights()[1][age])
        assert bound < 0.000335 and abs(bound - row["max_held_bound"]) < 1e-9
        predictions.extend(pred)
    assert len(predictions) == 64
    assert max(w[-1] for w in m.weights()[0]) < 0.01068


def test_deliberate_shift_and_disconnection():
    u = m.measurements()[:, 0]
    new, old = [m.joint.encode(np.outer(x, x.conj())) for x in m.ambiguity()]
    np.testing.assert_allclose(u[:-1] @ new, u[1:] @ old, atol=1e-12, rtol=0)
    # Swapping which HY position was launched never affects U with TH closed.
    closed = m.measurements(broad=True, joined=False)[:, 0]
    np.testing.assert_allclose(closed[:, 0], closed[:, 1], atol=1e-12, rtol=0)
    assert np.linalg.matrix_rank(closed, tol=1e-10) <= 64
    opened = m.measurements(broad=True)[:, 0]
    assert np.max(abs(opened[:, 0] - opened[:, 1])) > 0.05
