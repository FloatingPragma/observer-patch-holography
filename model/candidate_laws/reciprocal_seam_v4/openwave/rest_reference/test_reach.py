"""Independent support and interpolation tests for the sweep generator."""

import json
from pathlib import Path

import numpy as np
from mpmath import iv
from scipy.linalg import expm

from ...runner import check
from . import reach as r
from .test_return_bound import free_column

SAVED = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(r.read(), SAVED)


def test_endpoint_interval():
    previous = iv.dps
    try:
        iv.dps = 40
        z = free_column(6)[0]
        assert iv.mpf("-.00321143") < z.real < iv.mpf("-.00321142")
        assert iv.mpf(".00397345") < z.imag < iv.mpf(".00397346")
        assert iv.sqrt(z.real**2 + z.imag**2) > iv.mpf(".00510897")
    finally:
        iv.dps = previous


def alternating(n, slope=0.0):
    step = np.eye(n)
    for j in (0, 1):
        b = np.diff(np.eye(n), axis=0)[j::2]
        h = np.diag(slope * np.arange(n)) + np.pi / 4 * b.T @ b
        step = expm(-1j * h) @ step
    return step


def test_endpoint_basis_and_conserved_ranges():
    for n in range(2, 14):
        for slope in (0.0, 2 / 27):
            step = alternating(n, slope)
            powers = [0] + [(-1) ** j * ((j + 1) // 2) for j in range(1, n)]
            columns = np.stack(
                [np.linalg.matrix_power(step, t)[:, 0] for t in powers], axis=1
            )
            assert np.max(abs(np.tril(columns, -1))) < 1e-13
            assert np.min(abs(np.diag(columns))) > 1e-4
            # Independently count real combinations of the n eigenprojectors
            # whose entries beyond distance D all vanish.
            k = r.c.generator(step)
            _, vectors = np.linalg.eigh(k)
            basis = np.einsum("ij,kj->ikj", vectors, vectors.conj())
            for d in range(n - 1):
                mask = np.triu_indices(n, d + 1)
                tails = basis[mask]
                rank = np.linalg.matrix_rank(np.vstack([tails.real, tails.imag]), 1e-10)
                assert n - rank == 1 + 2 * (d // 2)
            assert abs(k[-1, 0]) > 1e-7


def test_controls():
    # Leave out one link. Both segments can now be priced independently.
    step = np.eye(7, dtype=complex)
    step[:3, :3] = alternating(3)
    step[3:, 3:] = alternating(4)
    assert abs(r.c.generator(step)[-1, 0]) < 1e-14
    # With all links present a short conserved comparison still exists.
    u = alternating(7)
    short = (u + u.conj().T) / 2
    np.testing.assert_allclose(u @ short, short @ u, atol=1e-13)
    assert abs(short[-1, 0]) < 1e-14
    assert np.linalg.norm(expm(-1j * short) - u) > 1
    for row in SAVED["trials"]:
        assert row["cut_first_return"] > 1.6e-5
        assert row["right_end"][1] == 0
        assert abs(row["contrasts"][1]) > 0.0079
