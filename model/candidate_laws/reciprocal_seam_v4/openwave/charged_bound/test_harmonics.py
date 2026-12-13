"""The separated comparison using direct product trajectories and a single leaf gate."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import harmonics as h


def columns(layers, start, slope, forward, backward):
    # Direct matrix exponential with site prices before and after each visit.
    sites = np.arange(2049)
    g = h.b.RATE
    cost = slope * sites / 108
    diag = np.exp(-1j * cost)
    gate = expm(
        -1j * (np.diag([0.0, slope / 108]) + g * np.array([[1.0, -1.0], [-1.0, 1.0]]))
    )

    def evolve(mode):
        v = np.zeros(2049, complex)
        v[start] = 1
        out = [v]
        for _ in range(forward if mode == 1 else backward):
            for layer in layers[::mode]:
                i = np.array(layer)
                old = np.stack((v[i], v[i + 1]))
                v = v * (diag if mode == 1 else diag.conj())
                p = gate if mode == 1 else gate.conj().T
                v[i], v[i + 1] = (p @ old) * (diag[i] if mode == 1 else diag[i].conj())
            out.append(v)
        return out

    return np.array(evolve(-1)[:0:-1] + evolve(1))


def test_direct_joint():
    space = h.b.Space(0, 23)
    start = (3, 9, 15, 21)
    point = h.b.indices(np.array(start))
    layers = [list(range(j, 23, 2)) for j in (0, 1)]
    w = np.zeros((space.size, 4, 1), complex)
    w[point, 1, 0] = 1
    for plan in h.b.layers_for(space, layers):
        h.b.step(w, plan, np.exp(-1j * space.cost / 108), 1)
    prod = np.ones(space.size, complex)
    for i, (owner, slope) in enumerate(zip(start, h.SLOPES, strict=True)):
        v = columns(layers, owner, slope, 1, 0)
        prod *= v[-1, space.x[i]]
    np.testing.assert_allclose(prod, w[:, 1, 0], atol=1e-13, rtol=0)
    assert not np.any(w[:, [0, 2, 3], 0])


def test_full_product_gram():
    data, _, layers, _ = h.b.setup()
    raw = h.run()
    h.b.check(raw, json.loads(Path(h.__file__).with_suffix(".json").read_bytes()))
    gram = np.ones((78, 78), complex)
    for i, (owner, slope) in enumerate(zip(h.HOME, h.SLOPES, strict=True)):
        v = columns(layers, owner, slope, 45, 32)
        assert raw["holders"][i] == data["source_offsets"][owner]
        lo, hi = np.nonzero(abs(v).sum(axis=0))[0][[0, -1]]
        assert [int(lo), int(hi)] == raw["outcome_cones"][i]
        gram *= v.conj() @ v.T
    vec = h.pulse()
    forms = []
    for j in range(14):
        forms.append(np.diag(vec.conj().T @ gram[:65, j : j + 65] @ vec))
    trial = (np.asarray(forms) / forms[0]) @ raw["weights"]
    np.testing.assert_allclose(
        trial, h.score(h.build(layers, 77)) @ raw["weights"], atol=1e-12, rtol=0
    )
    target = np.array(raw["active"]) @ np.array([1.0, 1j])
    np.testing.assert_allclose(trial[:13], target[:13], atol=1e-12, rtol=0)
    assert abs(trial[-1].real - target[-1].real) > 0.047


def test_uniform_error_perturbation():
    _, _, layers, _ = h.b.setup()
    a = h.coordinates(h.score(h.build(layers, 77)))
    b = h.coordinates(h.reference(layers, 13)[0])
    # Shift an entire target box corner against each weight.
    inv = np.linalg.inv(a)
    for row in inv:
        rhs = b.copy()
        rhs[1:] -= 0.00004 * np.sign(row[1:])
        x = np.linalg.solve(a, rhs)
        assert x.min() > 0.00015 and abs(x.sum() - 1) < 1e-12
