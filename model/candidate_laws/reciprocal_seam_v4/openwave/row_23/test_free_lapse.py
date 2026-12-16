"""Certificate and an independent direct evolution on registered 1235."""

import json

import numpy as np
from scipy.linalg import expm

from . import free_lapse as f
from ..row_26 import probe_guide


def test_all_time_control():
    rows = f.report()
    assert rows == json.loads(f.OUT.read_text())
    assert rows["rank_with_identity"] == 14
    a, b = rows["arms"].values()
    assert min(np.subtract(a["rates"], b["rates"])) == 0
    assert (a["q"][2], b["q"][2]) == (17, 21)
    assert (a["left"], b["left"]) == (555, 63)
    assert (124 * a["q"][2] + sum(a["q"][:2])) == (124 * b["q"][2] + sum(b["q"][:2]))
    # Source profile q3 + gamma*(q1+q2), impulses on all 13 active gates.
    c = f.profiles(dict(zip(f.SLOTS, np.eye(13), strict=True)))[0]
    half = c[2] + (c[0] + c[1]) / 2
    assert half.min() == 0 and half[f.SLOTS.index((-1, 1))] == 0
    assert c[2, f.SLOTS.index((-1, 1))] == -1
    assert (a["held_p56_3"], b["held_p56_3"]) == (69, 9)
    samples = []
    for rho in f.inputs().values():
        stream = []
        np.testing.assert_allclose(rho, rho.conj().T, rtol=0, atol=1e-14)
        np.testing.assert_allclose(rho.trace(), 1, rtol=0, atol=1e-14)
        assert np.linalg.eigvalsh(rho)[0] > -1e-14
        x = f.n.pull(f.n.F @ f.n.F, rho)
        for t in range(-4, 10):
            matching = f.n.P[(1 + t) % 2 :: 2]
            rates = np.einsum("ijk,kj->i", matching, x).real
            stream.extend(rates)
            # Distinct disjoint odd outcomes never coexist here.
            for i, p in enumerate(matching):
                for other in matching[i + 1 :]:
                    assert abs(np.trace(p @ other @ x)) < 1e-14
            assert min(rates) > -1e-14
            u = (f.n.B, f.n.A)[t % 2]
            x = u @ x @ u.conj().T
        samples.append(stream)
    assert min(np.subtract(*samples)) > -1e-14


def test_registered_derivative_and_hold():
    sheet = probe_guide.registration()["1235"]
    s, cal, start, _ = probe_guide.open_guide(sheet, (), (), field=0)
    assert [set(c) for c in cal] == [{(2, 3), (4, 5)}, {(1, 2), (3, 4), (5, 6)}]
    links = [s.edges.index(tuple(sheet[0][k : k + 2])) for k in range(5)]
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    walk = start
    for t in range(-4, 0):
        walk = gates[t % 2] @ walk
    prepare = walk.conj().T @ start
    launch = start @ prepare
    walk = launch
    actual = {}
    for t in range(-4, 4):
        for i, _ in cal[t % 2]:
            branch = (walk - walk[s.swaps[links[i - 1]]]) / 2
            actual[t, i] = branch.conj().T @ branch
        walk = gates[t % 2] @ walk
    for obs, expected in zip(f.profiles(actual), f.stress.frame(1), strict=True):
        np.testing.assert_allclose(obs, expected, atol=2e-13, rtol=0)
    np.testing.assert_allclose(f.forecast(actual), actual[3, 5], atol=2e-13, rtol=0)
    for name, rho in f.inputs().items():
        rates = [np.trace(actual[key] @ rho) for key in f.SLOTS + ((2, 4), (3, 5))]
        ref = f.report()["arms"][name]
        np.testing.assert_allclose(
            np.array(rates) * f.DEN,
            ref["rates"] + [ref["p45_2"], ref["held_p56_3"]],
            atol=2e-11,
            rtol=0,
        )

    def perturb(step, weights):
        u = launch
        for t in range(-4, 2):
            h = s._generator(s.layers[t % 2]).astype(complex)
            for i, _ in cal[t % 2]:
                h += step * weights.get((t, i), 0) * s._generator([links[i - 1]])
            u = expm(-1j * h) @ u
        return u

    q, _, _ = f.stress.frame(1)
    weights = {(-3, 1): 2, (-2, 2): 1, (-1, 1): -1, (-1, 3): 1}
    coarse = {**weights, (-1, 1): 1, (0, 2): 1, (1, 1): 2}
    step = 1e-5
    for w, target in [(weights, q[2]), (coarse, sum(q[:3]))]:
        derivative = (perturb(step, w) - perturb(-step, w)) / (2 * step)
        observed = 1j * perturb(0, w).conj().T @ derivative
        np.testing.assert_allclose(observed, np.pi / 2 * target, atol=2e-8, rtol=0)
