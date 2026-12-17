"""Test with an independent spectral calculation, including correlated cut inputs."""

import json
import math
from itertools import product

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.mirror.entropy import (
    arm as a,
)


@pytest.fixture(scope="module")
def receipt():
    raw = a.result()
    assert json.loads(json.dumps(raw)) == json.loads(
        (a.HERE / "receipt.json").read_text()
    )
    return raw


def density(key):
    grouped = {}
    for (w, links, tape), z in a.launch(key).items():
        assert not any(links)
        vector = grouped.setdefault((tape, w[-1]), np.zeros(3, complex))
        vector["VNF".index(a.labels(w))] += z
    return sum(np.outer(v, v.conj()) for v in grouped.values())


def entropy(rho):
    values = np.linalg.eigvalsh(rho)
    assert min(values) > -1e-10
    return -sum(p * math.log(p) for p in values if p > 1e-13)


def binary(rho):
    hits = np.zeros(4)
    for i, j in product(range(3), repeat=2):
        hits[2 * (i == 1) + (j == 1)] += rho[3 * i + j, 3 * i + j].real
    return np.diag(hits)


def test_reference_and_custody(receipt):
    m = np.array(receipt["reference"]["joint_eighths"]) / 8
    assert np.array_equal(m.sum(axis=1), np.full(4, 0.25))
    q = (density("P0") + density("R0")) / 2
    np.testing.assert_allclose(q, np.diag(m.sum(axis=0)), atol=1e-14)
    np.testing.assert_allclose(
        np.log(m.sum(axis=0) / m.max(axis=0)), [a.LAMBDA, 0, a.LAMBDA]
    )
    for key in ("P0", "R0", "V"):
        assert a.tap(key) == pytest.approx({"P0": 0.25, "R0": 0, "V": 0}[key])
    for row in receipt["observed_reference"]:
        lo, hi = row["sharp_gain_interval"]
        assert lo < a.LAMBDA < hi


def test_held_spectra_and_slopes(receipt):
    stats = receipt["summary"]
    assert stats["central_dS_signs"] == stats["activation_dS_signs"] == 32
    assert stats["opposite_signs"] == 0
    assert stats["resolved_sharp_gaps_local"] == 33
    assert stats["resolved_sharp_gaps_mirror"] == 28
    for row in receipt["comparisons"]:
        q, r = map(density, row["arms"])
        full = np.kron(q, r)
        n = (q[1, 1] + r[1, 1]).real
        s = entropy(full)
        sharp = entropy(np.diag(np.diag(full)))
        ds = a.LAMBDA * (n - 0.5)
        for name, value in (
            ("S_from_mirror", s),
            ("S_from_local", s),
            ("S_sharp", sharp),
            ("dS_from_mirror", ds),
            ("dS_from_activation", ds),
            ("relative_entropy", math.log(16) - a.LAMBDA * (2 - n) - s),
        ):
            lo, hi = row[name]
            assert lo <= value <= hi


def test_zero_work_and_nonzero_output(receipt):
    coef = receipt["same_work"]
    assert coef["sampled"][1] + coef["radius"] < 0 < coef["sampled"][2] - coef["radius"]
    p, r = density("P0"), density("R0")
    ref = np.kron(p + r, p + r) / 4
    direction = np.kron(p - r, p - r)
    assert np.trace(direction) == pytest.approx(0)
    for t in [-0.15, 0.15]:
        rho = ref + t * direction
        assert entropy(rho) < entropy(ref)
        marginal = np.trace(rho.reshape(3, 3, 3, 3), axis1=1, axis2=3)
        np.testing.assert_allclose(marginal, (p + r) / 2, atol=1e-14)


def test_fixed_centre_and_unequal_readers(receipt):
    sw = np.array(receipt["after_two_contact_swap"])
    p, r = density("P0"), density("R0")
    ref = (p + r) / 2
    for i, w, move in [(0, p, -0.25), (1, r, 0.5)]:
        diff = np.diag(sw[i]) - w
        assert diff[0, 0] == pytest.approx(0)
        assert diff[1, 1] == pytest.approx(move)
        h = 1e-5
        ds = (entropy(ref + h * diff) - entropy(ref - h * diff)) / (2 * h)
        assert ds == pytest.approx(a.LAMBDA * move, abs=1e-9)
        assert abs(ds - a.COARSE * move) > 0.15


def test_full_25_direction_derivative():
    # Algebraic checks on the full cut, extending the product preparation menu.
    reference = (density("P0") + density("R0")) / 2
    ref = np.kron(reference, reference)
    d = np.diag([0, 1, 0])
    N = np.kron(d, np.eye(3)) + np.kron(np.eye(3), d)
    basis = [np.diag(v) for v in np.eye(3)]
    basis += [
        np.array([[0, 0, 0], [0, 0, w], [0, np.conjugate(w), 0]]) for w in (1, 1j)
    ]
    for x, y in product(basis, repeat=2):
        m = np.kron(x, y)
        delta = m - ref * np.trace(m)
        h = 1e-6
        e = np.trace(delta @ N).real
        for read, g in ((lambda q: q, a.LAMBDA), (binary, a.COARSE)):
            grad = (entropy(read(ref + h * delta)) - entropy(read(ref - h * delta))) / (
                2 * h
            )
            assert grad == pytest.approx(g * e, abs=1e-8)
        a1 = ref + 0.005 * delta
        occ = np.trace(a1 @ N).real
        assert entropy(a1) + a.LAMBDA * (2 - occ) <= math.log(16) + 1e-12
        assert entropy(binary(a1)) + a.COARSE * (2 - occ) <= math.log(16) + 1e-12


def test_coherence_distinguishes_matched_work(receipt):
    ref = (density("P0") + density("R0")) / 2
    target = density("R2")
    np.testing.assert_allclose(np.diag(ref), np.diag(target), atol=1e-14)
    read = receipt["coherent_control"]
    assert read["mirror_gap_lower"] > 0.08
    assert entropy(ref) - entropy(target) == pytest.approx(read["exact_entropy_loss"])
    mid = (ref + target) / 2
    diff = ref - target
    h = 1e-6
    ds = (entropy(mid + h * diff) - entropy(mid - h * diff)) / (2 * h)
    assert ds == pytest.approx(read["middle_slope_toward_reference"], abs=2e-9)
    assert ds > 0.1
