"""Check the spectral order from five visits, and the measured slope control."""

from fractions import Fraction as F
import json

import numpy as np
from scipy.linalg import expm

from . import edge_whole as e
from . import source_transport as source
from .history_check import compare

DATA = json.loads(e.OUT.read_bytes())


def test_exact_prefix_certificate_and_held_rates():
    compare(
        e.read(),
        DATA,
        ("outer_inner_repeat", "triple", "score", "triple_slopes", "whole_slope"),
    )
    c = DATA["certificate"]
    assert len(c["prefix_lower"]) == 19
    assert np.min(c["prefix_lower"], axis=0)[0] * 8 > 5 * c["scale"]
    assert np.min(c["prefix_lower"]) > 0
    cases = DATA["trials"]
    local, whole, matched = (cases[k] for k in ("local", "whole", "matched"))
    assert matched["outer_inner_repeat"] == local["outer_inner_repeat"]
    assert matched["triple_slopes"] == [0] * 3 and matched["score"] == local["score"]
    assert matched["whole_slope"] > DATA["unit"] * 0.009
    assert np.subtract(*whole["outer_inner_repeat"]) > DATA["unit"] * 0.007
    # Rational weight bounds from test_edge_calibration. H/L multiplicity 8.
    assert F(8 * (710 - 469), 10000 + 8 * (711 + 469) + 334) > F("0.0975")
    assert 50 * F("0.001") < F("0.0975")


def test_whole_spectrum_from_undisturbed_active_signs():
    src = e.edge.src
    q, layers = e.charge()
    eye = np.eye(243)
    pos = np.arange(243).reshape((3,) * 5)
    p = [(eye - eye[pos.swapaxes(j, j + 1).ravel()]) / 2 for j in range(4)]
    u = eye
    score = np.zeros_like(q)
    for j, weights in enumerate(source.WINDOW):
        a, b = (3, 1) if j % 2 else (0, 2)
        score += u.conj().T @ (weights[0] * p[a] + weights[1] * p[b]) @ u
        u = layers[j % 2] @ u
    f = layers[1] @ layers[0]
    assert np.array_equal(score, q) and np.array_equal(f @ q, q @ f)
    values, vecs = np.linalg.eigh(score)
    rows = e.lines.read()
    for i in DATA["certificate"]["order"]:
        x, y = np.array(rows["xy"][i]) / rows["scale"]
        v = vecs[:, abs(values - 9 * x - 4 * y) < 1.31e-8]
        assert v.shape[1] == rows["ranks"][i]
        rho = v @ v.conj().T / v.shape[1]
        rates = [np.vdot(op, rho).real for op in p]
        np.testing.assert_allclose(rates, [x, y, y, x], rtol=0, atol=1e-9)
        observed = src.branch_meter(rho)[1]
        expect = np.array(rows["B"][i][:3]) / rows["scale"]
        np.testing.assert_allclose(observed, expect, atol=1e-9, rtol=0)


def test_equal_score_with_nonzero_whole_entropy_slope():
    src = e.edge.src
    g = 2 * src.o.patch.prepare()[0] / 7
    q, layers, cases = e.preparations(g)
    f = layers[1] @ layers[0]
    for rho in cases.values():
        assert np.linalg.norm(f @ rho - rho @ f) < 1e-13
    true = expm(-g * q)
    assert np.linalg.norm(true / np.trace(true) - cases["whole"]) < 1e-13
    trial = cases["matched"]
    ref = cases["local"]
    for j in range(4):
        assert np.linalg.norm(src.o.region(trial - ref, j, 2)) < 1e-13

    # Independent change of von Neumann entropy by symmetric differencing.
    def entropy(h):
        p = np.linalg.eigvalsh(ref + h * (trial - ref))
        assert p.min() > 0
        return -p @ np.log(p)

    step = 1e-4
    assert abs((entropy(step) - entropy(-step)) / (2 * step) - 0.00907943548) < 1e-8
