"""A calibrated modular action on both complete pair registers and its area test."""

from itertools import combinations_with_replacement, product
from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...research.free_records.box import cli
from ...source import check_chart
from ..local_energy import branch
from . import entropy

WORDS = list(product((1, 2, 3), repeat=3))
IDENTITY = np.eye(27)
PAIR = np.eye(9)
S = PAIR.reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
ODD = (PAIR - S) / 2
EVEN = PAIR - ODD
NAMES = (0, 16, 12)


def project(x):
    return np.outer(x, x.conj())


def triple():
    anti = np.zeros(27)
    for i, (x, y, z) in enumerate(WORDS):
        anti[i] = (y - x) * (z - x) * (z - y) / 2
    assert anti @ anti == 6
    return IDENTITY - project(anti) / 6


def layer_matrices():
    # The same gradient for every word, with the lower held at 3.
    source = entropy.sector()
    assert source.edges == ((16, 12), (0, 16))
    result = np.zeros((2, 27, 27), complex)
    for counts in combinations_with_replacement((1, 2, 3), 3):
        sector = Sector(source.edges, dict(zip(NAMES, counts, strict=True)), (-1, -2))
        assert set(sector.fluxes) == {(-1, -2)}
        ids = [
            WORDS.index(tuple(word[sector.owners.index(j)] for j in NAMES))
            for word in sector.words
        ]
        a = np.column_stack([sector.evolve(1, e) for e in np.eye(len(ids))])
        sweep = np.column_stack([sector.evolve(2, e) for e in np.eye(len(ids))])
        for target, u in zip(result, (a, sweep @ a.conj().T), strict=True):
            target[np.ix_(ids, ids)] = u
    return result


def pair(mat, j):
    v = mat.reshape(3, 9, 3, 9) if j == 0 else mat.reshape(9, 3, 9, 3)
    return np.trace(v, axis1=0, axis2=2) if j == 0 else np.trace(v, axis1=1, axis2=3)


def lift(mat, j):
    return np.kron(np.eye(3), mat) if j == 0 else np.kron(mat, np.eye(3))


def hermitian_log(x):
    d, q = np.linalg.eigh(x)
    assert min(d) > 0
    return (q * np.log(d)) @ q.conj().T


def mean(rho, op):
    r = np.trace(rho @ op)
    assert abs(r.imag) < 1e-12
    return float(r.real)


def delayed(visits):
    sweep = visits[1] @ visits[0]
    # Calibrate out the common phase with 111 on a matched reference.
    v = sweep / sweep[0, 0]
    moments = [IDENTITY, v, v @ v, v @ v @ v]
    blocked = (v - IDENTITY) @ (3 * v + 2j * (IDENTITY - v @ v)) / 6
    np.testing.assert_allclose(blocked, IDENTITY - triple(), rtol=0, atol=1e-13)
    return moments, IDENTITY - blocked


def recover(j, moments, allowed, reference, g, gain):
    w = pair(allowed, j)
    rho = pair(reference, j)
    k = -hermitian_log(rho)
    np.testing.assert_allclose(hermitian_log(w) + k, log(26) * PAIR, rtol=0, atol=1e-13)
    tests = []
    for sign in [1, -1]:
        y = (PAIR[1] + sign * PAIR[3]) / sqrt(2)
        probe = lift(project(y), j) / 3
        z = np.array([np.trace(probe @ u) for u in moments])
        result = 1 - np.dot([-2j, -3 + 2j, 3 + 2j, -2j], z) / 6
        assert abs(result - mean(probe, allowed)) < 1e-13
        tests.append(
            dict(
                sign=sign,
                delays=np.column_stack([z.real, z.imag]).tolist(),
                accepted=float(result.real),
                pair_frequency=mean(rho, project(y)),
            )
        )
    gap = log(tests[0]["accepted"] / tests[1]["accepted"])
    if gain is None:
        gain = gap / (2 * g)
    assert abs(gap - log(9 / 8)) < 1e-13
    centred = k - log(26 / 3) * PAIR
    np.testing.assert_allclose(centred, gain * 2 * g * ODD, atol=1e-13, rtol=0)
    return expm(-1j * lift(centred, j) / gain), tests, gain


def resolution():
    eps = 0.001
    error = 2 * sqrt(2) * eps * (2 * sqrt(13) + 2) / 6
    low, high = log((1 - error) / (8 / 9 + error)), log((1 + error) / (8 / 9 - error))
    assert 0.108 < low < log(9 / 8) < high < 0.128
    return dict(plus_error=eps, acceptance_error=error, log_ratio_interval=[low, high])


def variation():
    x, y = IDENTITY[WORDS.index((1, 2, 1))], IDENTITY[WORDS.index((2, 1, 1))]
    return -np.outer(x, y) - np.outer(y, x)


def read(mounted=False):
    info = check_chart(mounted)
    g = branch.read(mounted)["g"]
    beta = None
    visits = layer_matrices()
    moments, allowed = delayed(visits)
    ref = triple() / 26
    derived = []
    records = []
    for j, u in enumerate(visits):
        np.testing.assert_allclose(u @ ref @ u.conj().T, ref, rtol=0, atol=1e-14)
        action, bank, beta = recover(j, moments, allowed, ref, g, beta)
        np.testing.assert_allclose(action, u / u[0, 0], rtol=0, atol=1e-13)
        derived.append(action)
        records.append(bank)
    d = variation()
    np.testing.assert_allclose(triple() @ d @ triple(), d, rtol=0, atol=1e-14)
    assert np.linalg.eigvalsh(ref - d / 52)[1] > 0
    marker = np.diag([float(x == 2) for x, _, _ in WORDS])
    actual = d
    rows = []
    for n in range(7):
        np.testing.assert_allclose(actual, d, rtol=0, atol=2e-13)
        odd = [mean(pair(d, j), ODD) for j in range(2)]
        freq = [mean(ref + t * actual, marker) for t in (1 / 52, -1 / 52)]
        rows.append(
            dict(
                count=n,
                odd_derivatives=odd,
                entropy_derivatives=[log(9 / 8) * p for p in odd],
                marker_at_0=freq,
            )
        )
        u = derived[n % 2]
        d = u @ d @ u.conj().T
        v = visits[n % 2]
        actual = v @ actual @ v.conj().T
    np.testing.assert_allclose(
        rows[2]["marker_at_0"], [1 / 3 - 1 / 104, 1 / 3 + 1 / 104], atol=1e-13, rtol=0
    )
    return dict(
        release=info["release"],
        seed=info["seed"],
        manifest_sha256=info["manifest_sha256"],
        order=list(NAMES),
        support_probability=26 / 27,
        g=g,
        gain=beta,
        entropy_per_odd=log(9 / 8),
        phase_per_odd=2 * g,
        sign_only_per_odd=log(9 / 4),
        pair_checks=records,
        variation=rows,
        resolution=resolution(),
        proper_area=None,
        stress=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
