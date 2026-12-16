"""Check the pulse inversion and the distinction between local and joint costs."""

import json
from fractions import Fraction as F
from itertools import product

import numpy as np

from . import q_load as q


def test_receipt_and_retuned_control():
    saved = json.loads(q.OUT.read_bytes())
    assert saved == json.loads(json.dumps(q.report(), default=str))
    p, h, panel, ids = q.qa.qr.apparatus()
    edges = {k: tuple(d) for k, d in saved["links"].items()}
    phase = q.qa.PHASE
    # The material reference and the two arms are read separately.
    a, b, _ = q.qa.phase_reference(panel, ids, phase)
    assert abs(np.arccos((a - b) / (a + b)) / 4 - float(phase)) < 1e-13
    initial = q.qa.qr.sharp(h, panel, ids[-1], True)
    gains = {"AB": 1, "remote": F(-3, 2), "shared": F(2, 3)}
    rec = q.record(p.chart, initial, edges, {k: t * phase for k, t in gains.items()})
    for j in q.FRAMES:
        d = q.decode(rec, j)
        assert d["relative_phase"] == gains[j]
        old = saved["mixed_cost_over_AB_phase"][j]
        assert d["centred"] == gains[j] * F(old["centred"])
        for name in ("two_writes", "principal"):
            assert d[name] == sorted(gains[j] * F(y) for y in old[name])
    limits = saved["ratios_with_error"]
    assert max(abs(F(x)) for x in limits["centred"]) < F(".00201")
    lo, hi = map(F, limits["principal"])
    assert F("-.0642") < lo < hi < F("-.0247")


def test_clipped_spectral_control():
    # Independent finite example. The rigorous bounds do not discard exterior modes.
    data = json.loads(q.OUT.read_text())
    g = q.qa.qr.apparatus()[0].chart
    edges = sorted({min(d, d[::-1]) for bd in g.boundary for d in bd})
    c = np.zeros((len(g.area), len(edges)))
    for f, bd in enumerate(g.boundary):
        for d in bd:
            c[f, edges.index(min(d, d[::-1]))] = 1 if d < d[::-1] else -1
    k = c / (3 * np.sqrt(g.area)[:, None])
    vals, basis = np.linalg.eigh(k @ k.T)
    assert min(vals) > 0 and max(vals) < 1
    omega = np.arccos(1 - vals / 2)
    modes = {}
    for j, link in data["links"].items():
        d = tuple(link)
        modes[j] = (
            (1 if d < d[::-1] else -1) * basis.T @ k[:, edges.index(min(d, d[::-1]))]
        )
    for j in q.FRAMES:
        d = data["mixed_cost_over_AB_phase"][j]

        # In normalized magnetic coordinates each pulse displaces by −9 K e.
        def mixed(prices, j=j):
            return sum(
                a * b * (prices @ (9 * (a * modes["AB"] + b * modes[j])) ** 2)
                for a, b in product((-1, 1), repeat=2)
            ) / (4 * 108 * float(q.qa.PHASE))

        assert abs(mixed(np.ones_like(vals)) - float(F(d["centred"]))) < 1e-13
        log = mixed(omega / np.sin(omega))
        for key in ("two_writes", "principal"):
            lo, hi = map(F, d[key])
            assert float(lo) < log < float(hi)


def test_commuting_controllers():
    # Two local meters coupled to a common control bit, including initial entanglement.
    eye = np.eye(2)
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])

    def tensor(a, b, c):
        return np.kron(np.kron(a, b), c)

    p = (eye + z) / 2
    q0 = (eye - z) / 2
    initial = np.arange(1, 9) + 1j * np.arange(9, 1, -1) ** 2
    initial = initial / np.linalg.norm(initial)
    u = tensor(p, eye, eye) + tensor(q0, x, eye)
    v = tensor(q0, eye, eye) + tensor(p, eye, z)
    assert np.array_equal(u @ v, v @ u)

    def contrast(h):
        score = 0
        for a, b in product((-1, 1), repeat=2):
            state = (u if a > 0 else np.eye(8)) @ (v if b > 0 else np.eye(8)) @ initial
            score += a * b * np.vdot(state, h @ state).real / 4
        return score

    assert abs(contrast(tensor(eye, z, eye) + tensor(eye, eye, x))) < 1e-14
    # On a common trigger, even commuting operations can change a joint store.
    v = tensor(p, eye, eye) + tensor(q0, eye, z)
    assert np.array_equal(u @ v, v @ u)
    assert abs(contrast(tensor(eye, z, x))) > 1e-3
