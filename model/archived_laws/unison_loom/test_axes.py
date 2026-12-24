"""Compare the inverse with the original five-level operations on recorded layouts."""
from hashlib import sha256
from itertools import permutations, product
import json

import numpy as np
import pytest
from scipy.special import ndtr

from ..chime import ports
from . import axes
from .law import HERE, BOOKINGS
from .reader import layout


def panel(level, seed):
    name = f"L{level}-{seed}"
    record = (HERE/"records"/name/"home.json").read_bytes()
    item = json.loads((HERE/"manifest.json").read_text())[name]
    assert sha256(record).hexdigest() == item["files"]["home.json"]
    assert item["writes"] >= 1
    return json.loads(record)


def forward(order, z, backwards=(False,)*3):
    # Use the full code, strip the known signed phase after transport.
    w = np.eye(5)
    for port, angle, back in zip(order, z, backwards, strict=True):
        g = ports.pulse(port, angle)
        w = (g.conj().T if back else g) @ w
    phase = np.sum(np.where(backwards, -z, z))
    return np.exp(.5j*phase)*w[3:, 3:]


def test_archived_layouts():
    orders = list(permutations(axes.PORTS))
    required = {l+r for l in orders for r in orders if l[-1] == r[-1]}
    assert len(required) == 12
    for l, seed in BOOKINGS:
        mesh = layout(panel(l, seed))
        rows = [edges for _, ids, _ in mesh.rings for edges in ids if len(edges) == 6]
        assert len(rows) == {1: 30, 2: 150}[l]
        assert all(len(set(row)) == 6 for row in rows)
        assert {tuple(mesh.port[row]) for row in rows} == required


def test_reachability_and_spinor_sign():
    gram = ports.M[list(axes.PORTS)] @ ports.M[list(axes.PORTS)].T
    np.testing.assert_allclose(gram[np.triu_indices(3, 1)], -1/np.sqrt(5), atol=1e-15)
    for order in permutations(axes.PORTS):
        a, b, c = ports.M[list(order)]
        delta = np.arctan2(c @ np.cross(b, a), c @ a - 1/5)
        for beta in [0., delta, delta+np.pi, delta+1e-8, delta+np.pi-1e-8]:
            x = forward(order, np.array([.3, beta, -.71]))
            for target in [x, -x]:
                z = axes.inverse(order, target)
                np.testing.assert_allclose(forward(order, z), target, atol=2e-13, rtol=0)
        # Rotate a onto -c. This chart fails and the other first port succeeds.
        axis = np.cross(a, -c)
        y = axes.turn(axis/np.linalg.norm(axis), np.arccos(-a @ c))
        with pytest.raises(ValueError, match="outside"):
            axes.inverse(order, y)
        alternative, angles = axes.choose(y, order[-1])
        assert alternative[0] == order[1]
        np.testing.assert_allclose(forward(alternative, angles), y, atol=2e-13, rtol=0)


def test_joint_support_and_traversal():
    x = np.array([.3, -.5, .7, .9])
    targets = [*np.eye(4), -np.eye(4)[0], x/np.linalg.norm(x)]
    info = panel(1, 6092)
    words = set()
    for a, b, last in product(targets, targets, axes.PORTS):
        setting = axes.solve(info, a, b, last)
        words.add(setting.word)
        for sl, target in [(slice(3), axes.unitary(a)),
                           (slice(3, 6), axes.unitary(b).conj().T)]:
            order = setting.word[sl]
            assert order[-1] == last
            t = ports.M[last] @ axes.rotate(target, ports.M[order[0]])
            assert -.59 <= t <= .99
            actual = forward(order, setting.z[sl], setting.backwards[sl])
            np.testing.assert_allclose(actual, target, atol=2e-13, rtol=0)
        z = abs(setting.z)
        radius = .01
        d = radius*2/3
        mass = np.prod(ndtr(-z+d)-ndtr(-z-d))
        assert 0 < axes.support_bound(z, radius) <= mass
        whole = forward(setting.word, setting.z, setting.backwards)
        np.testing.assert_allclose(np.trace(whole)/2, a @ b, atol=2e-13, rtol=0)
    assert len(words) == 12


def test_reject_invalid_targets():
    for invalid in ([0.]*4, [np.nan, 0, 1, 0], np.diag([1, -1])):
        with pytest.raises(ValueError):
            axes.choose(invalid, 0)
