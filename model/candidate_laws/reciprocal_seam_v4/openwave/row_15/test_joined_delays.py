"""Do the three actual delay arms select the continued action on the same guide?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import joined_action as a
from . import local_join as j

DATA = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())
TAU = 2 * np.pi


def readings(layers, basis, q):
    """Port effects, adjacent complex comparison and actual visit sum on a line."""
    prev = basis
    history = []
    adjacent = 0
    visits = 0
    for h, gate in layers:
        history.append(prev)
        after = gate @ prev
        adjacent += prev.conj().T @ after / 3
        visits += prev.conj().T @ h @ prev
        prev = after
    np.testing.assert_allclose(prev, basis * np.exp(-1j * q), atol=1e-11, rtol=0)
    trials = q + TAU * np.arange(3)
    phases = np.exp(1j * np.outer(trials / 3, np.arange(3)))
    arms = np.einsum("nt,tij->nij", phases, history) / 3
    ports = arms.conj().transpose(0, 2, 1) @ arms
    eye = np.eye(basis.shape[1])
    np.testing.assert_allclose(ports.sum(0), eye, atol=1e-11, rtol=0)
    # One complex adjacent reading determines all three delay frequencies.
    t = np.exp(1j * trials / 3)[:, None, None] * adjacent
    pred = (eye + t + t.conj().transpose(0, 2, 1)) / 3
    np.testing.assert_allclose(ports, pred, atol=1e-11, rtol=0)
    return ports, visits


def layers(generators):
    return [(h, expm(-1j * h)) for h in generators]


def test_isolated():
    s, half, v, _ = j.setup()
    _, e, _, _, b = j.controls(s, half, v)
    local = layers(half._generator(g) for g in (*half.layers, ()))
    for q, col in zip(e, b.T, strict=True):
        ports, d = readings(local, col[:, None], q)
        assert np.min((ports[0] - ports[1:]).real) > 0.68395
        assert abs(d.item() - q) < 0.129
    # Keep both clocks locked, including their electric wait. Check the
    # entire coherent span at each repeated sum without resolving its labels.
    off = layers(s._generator(g) for g in (*s.layers[:2], ()))
    product = v @ np.kron(b, b)
    sums = (e[:, None] + e).ravel()
    labels = np.unique(sums.round(9))
    assert len(labels) == 19
    minimum = 1
    for label in labels:
        mask = sums.round(9) == label
        assert np.ptp(sums[mask]) < 1e-12
        q = sums[mask][0]
        ports, d = readings(off, product[:, mask], q % TAU)
        best = int(q // TAU)
        rivals = np.delete(ports, best, axis=0)
        minimum = min(minimum, np.min(np.linalg.eigvalsh(ports[best] - rivals)))
        assert np.linalg.norm(d - q * np.eye(mask.sum()), 2) < 0.258
    assert 0.019001 < minimum < 0.019002


def test_joined():
    raw = Path(j.__file__).with_suffix(".json").read_bytes()
    assert DATA["local_join_sha256"] == sha256(raw).hexdigest()
    local = json.loads(raw)
    s, half, v, _ = j.setup()
    _, _, steps, _, _ = j.controls(s, half, v)
    q, m = j.modes(steps[2] @ steps[1] @ steps[0])
    # Match only by the measured bare phase. Continuation is read from
    # the receipt, never supplied to the Fourier or visit tests.
    src = np.concatenate([row["lines"] for row in DATA["sectors"].values()])
    src = src[np.argsort(src % TAU)]
    np.testing.assert_allclose(src % TAU, q, atol=6e-9, rtol=0)
    sweep = layers(s._generator(g) for g in s.layers)
    results = [
        readings(sweep, col[:, None], angle) for angle, col in zip(q, m.T, strict=True)
    ]
    rates = np.array([r[:, 0, 0].real for r, _ in results])
    d = np.array([cost[0, 0].real for _, cost in results])
    assert np.min(np.diff(np.sort(rates), axis=1)[:, -1]) > 0.29971
    winner = rates.argmax(1)
    np.testing.assert_array_equal(np.bincount(winner), [83, 7])
    turn = (src // TAU).astype(int)
    np.testing.assert_array_equal(np.bincount(turn), [83, 7])
    assert [(i, x) for i, x in enumerate(turn - winner) if x] == [
        (5, 1),
        (6, -1),
        (8, 1),
        (11, -1),
    ]
    by_port = q + TAU * winner
    assert np.max(abs(by_port - d)) < 0.62055
    assert np.max(abs(src - d)) > 6.11431
    assert abs(min(by_port) - DATA["joined_minimum"]) < 6e-9
    for name, shot in zip(("plus", "minus"), DATA["shots"][:2], strict=True):
        population = np.array(local[name]["stationary"]) / local["unit"]
        # 90 rounded frequencies, prices < 8. Total rounding error < 4e-6.
        assert abs(population @ src - 8 * shot["joined_yes"]) < 4e-6
        assert abs(population @ src - 3.94807081) < 4e-6
        assert abs(population @ by_port - 4.13748280) < 4e-6
        assert abs(population @ d - 4.08686030) < 4e-6
