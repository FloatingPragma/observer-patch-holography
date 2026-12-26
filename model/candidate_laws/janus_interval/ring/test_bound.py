"""Audit the minimum directed covariance needed for a common response."""

import numpy as np
import pytest
import sympy as sp

from ...janus_carry.trial import neighbours
from . import reader


def test_compressed_area():
    b, s, c, u, v, w, a = sp.symbols("b s c u v w a", real=True)
    # No isotropy assumption. c, s stand for a common rotation of both rows.
    block = sp.Matrix([[u, v], [v, w]])
    rows = sp.Matrix([[1, 0], [b, sp.sqrt(1-b**2)]])*sp.Matrix([[c, s], [-s, c]])
    z = rows*block*rows.T/6 + sp.I*sp.Matrix([[0, -a], [a, 0]])
    assert sp.expand(36*(z.det()+a**2)-(1-b**2)*(c*c+s*s)**2*block.det()) == 0
    assert sp.expand(block.trace()**2-4*block.det()-(u-w)**2-4*v*v) == 0


@pytest.mark.parametrize("level", [0, 1])
def test_directed_minimum(level):
    _, faces, _ = reader.surface(neighbours(level))
    sizes = np.array(list(map(len, faces)))
    end, start = np.nonzero([[j in row for j in range(len(faces))] for row in faces])
    # Sum on arrival and reflect back along every incident arc.
    dest = np.eye(len(faces), dtype=np.int64)[:, end]
    orig = np.eye(len(faces), dtype=np.int64)[:, start]
    reverse = (start[:, None] == end) & (end[:, None] == start)
    step = (orig.T*(30//sizes)) @ dest - 15*reverse
    assert np.array_equal(step.T @ step, 225*np.eye(len(end)))
    adj = dest @ orig.T
    assert np.array_equal(dest @ step @ step + 225*dest, (adj*(30//sizes)) @ dest @ step)
    beta, modes = np.linalg.eigh(adj/np.sqrt(sizes[:, None]*sizes))
    beta = beta[:-1]
    p = (modes[:, :-1].T/np.sqrt(sizes)) @ dest
    q = p @ step/15
    sin = np.sqrt(1-beta**2)
    rows = np.vstack((p, (q-beta[:, None]*p)/sin[:, None]))
    np.testing.assert_allclose(rows @ rows.T, np.eye(len(rows)), atol=1e-12)

    # A mathematical witness, never used to generate a launch.
    weights = np.tile(0.5/sin, 2)
    sigma = (rows.T*weights) @ rows
    np.testing.assert_allclose(step @ sigma @ step.T/225, sigma, atol=1e-12)
    assert np.trace(sigma) == pytest.approx(sum(1/sin))
    for k in range(len(p)):
        pair = np.stack((p[k], q[k]))
        cov = pair @ sigma @ pair.T/6
        assert np.linalg.det(cov) == pytest.approx(1/144, abs=1e-13)
        assert np.linalg.det(0.99*cov) < 1/144
