"""One-sweep local price test with the smallest opposite integer step settings."""

from fractions import Fraction as F

import numpy as np

from ...research.free_records.box import cli
from ..threshold_readout import threshold as t
from ..threshold_readout.induced import calibration

SCALE = 10**6
EYE = np.eye(4)
SHARP = [0, 1, 3]
RAYS = np.vstack(
    [
        EYE[SHARP],
        [(EYE[i] + z * EYE[i + 1]) / np.sqrt(2) for i in range(3) for z in (1, 1j)],
    ]
)
P = np.array([np.outer(x, x.conj()) for x in RAYS])
Y = np.array([-1, 0, 1, -0.5, -0.5, 0, 0, 0.5, 0.5])


def sweep(offset):
    sector, fields, at = t.setup(t.BALANCE + offset * t.PULSE[1])
    assert sector.layers == ((0,), (1, 2))
    u = np.column_stack([sector.evolve(2, x[at])[np.argsort(at)] for x in EYE])
    return u, fields[np.argsort(at)]


def certify(rounded):
    """Exact inverse bounds for a bank rounded in millionths."""
    m = np.array([[F(int(x), SCALE) for x in row] for row in rounded], dtype=object)
    y = np.array([F(x) for x in Y], dtype=object)

    def inverse(matrix):
        aug = np.hstack([matrix, np.eye(9, dtype=object)])
        for j in range(9):
            k = next(k for k in range(j, 9) if aug[k, j])
            aug[[j, k]] = aug[[k, j]]
            aug[j] = aug[j] / aug[j, j]
            for k in range(9):
                if j != k:
                    aug[k] -= aug[k, j] * aug[j]
        result = aug[:, 9:]
        assert np.array_equal(matrix @ result, np.eye(9))
        return result

    j = inverse(m)
    assert abs(j).sum(axis=1).max() < 23
    assert abs(y @ j).sum() < 11
    # Two raw rates per difference, twice for data vs potential truth.
    delta = 9 * (F(4, 10000) + F(1, SCALE))
    assert 11 / (1 - 23 * delta) < 12
    g = inverse(-m - m.T)
    assert abs(g).sum(axis=1).max() < 16
    assert abs(y @ g).sum() < 8
    assert y @ g @ y < F(367, 100)
    e = F(18, SCALE)
    assert F(367, 100) + 8 * e * 16 / (1 - 16 * e) < 4


def record(rho):
    extended = np.vstack([RAYS, [(EYE[0] + z * EYE[2]) / np.sqrt(2) for z in (1, 1j)]])
    return np.einsum("ij,jk,ik->i", extended.conj(), rho, extended).real


def trial(u):
    launch = abs(RAYS.conj() @ RAYS.T).T ** 2
    received = abs(RAYS.conj() @ u @ RAYS.T).T ** 2
    m = received - launch
    rounded = np.rint(SCALE * m).astype(int)
    certify(rounded)
    # The measured Gram of the nine changes fixes one mixture on this guide.
    g = -m - m.T
    w = np.linalg.solve(g, Y)
    h = np.einsum("i,ijk->jk", w, P)
    z = u.conj().T @ h @ u - h
    assert np.linalg.norm(z) < 2
    rho = EYE / 4 + z / 8
    assert np.linalg.eigvalsh(rho).min() > 0
    final = u @ rho @ u.conj().T
    marked = u @ np.diag(rho.diagonal()) @ u.conj().T
    before, after = record(rho), record(final)
    np.testing.assert_allclose((after - before)[:9], Y / 8, rtol=0, atol=1e-14)
    np.testing.assert_allclose(
        (final - rho).diagonal(), [-1 / 8, 0, 0, 1 / 8], rtol=0, atol=1e-14
    )
    assert abs((after - before)[9] - Y[0] / 16) > 0.018
    assert abs(marked[3, 3] - final[3, 3]) > 0.09
    return dict(
        launch=launch.tolist(),
        terminal=received.tolist(),
        changes_millionths=rounded.tolist(),
        weights=w.tolist(),
        mixed=dict(
            initial=before.tolist(),
            final=after.tolist(),
            marked_final=record(marked).tolist(),
            signed_link_transfer=float((final - rho).diagonal()[2:].real.sum()),
        ),
    )


def read(mounted=False):
    chart = t.response.wiring(mounted)
    g, chi, sha = calibration()
    assert abs(g - np.pi / 4) < 1e-12 and abs(chi - 1 / 108) < 1e-12
    rows = []
    for offset in (-1, 1):
        u, fields = sweep(offset)
        assert np.all(abs(fields[:, [0, 2]]) == 2)
        jump = int(fields[3] @ fields[3] - fields[0] @ fields[0])
        assert jump == 8 * offset
        rows.append(
            dict(
                offset=offset,
                fields=fields.tolist(),
                step_per_sweep=2 * jump / 108,
                **trial(u),
            )
        )
    return dict(
        **chart,
        calibration_sha256=sha,
        trials=rows,
        frequency_error=0.0001,
        drift_floor_on_nine=1 / 81,
        drift_floor_on_mixtures=1 / 54,
    )


if __name__ == "__main__":
    cli(read, __file__)
