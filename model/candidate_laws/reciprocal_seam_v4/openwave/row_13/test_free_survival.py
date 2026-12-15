"""Can an observed split repeat after four more records on the same free input?"""

import json

import numpy as np

from . import free_pair_gap as pair, paid_survival as paid

# Per compressed effect. Includes spectral subspace calibration.
ERR = 2.01e-5


def read(z):
    """Measure on the two lines and equal sums with relative phase 1 or i."""
    responses = np.sum(abs(z @ pair.s.probes()) ** 2, axis=0)
    a, b, u, v = np.rint(1e12 * responses) / 1e12
    m = (a + b) / 2
    h = u - m + 1j * (m - v)
    matrix = np.array([[a, h], [h.conjugate(), b]])
    assert np.linalg.norm(matrix - z.conj().T @ z) < 4e-12
    return matrix


def exceeds(matrix, limit, uncertainty=ERR):
    assert np.linalg.eigvalsh(matrix)[0] > limit + uncertainty


def test_two_records():
    old = json.loads(paid.OUT.read_bytes())
    assert 2 * 1e-5 + 1e-10 + 4e-8 < ERR
    for side, phase in [("N", pair.N_PHASE), ("P", pair.P_PHASE)]:
        guide, lines = pair.lines(side, json.loads(phase.read_bytes()))
        x = lines.reshape(-1, 2)
        g, f = paid.p.f.panel(side)
        assert all(np.array_equal(a, b) for a, b in zip(guide, g.data, strict=True))
        assert np.linalg.norm(x.conj().T @ x - np.eye(2)) < 1e-10
        initial = x
        for start in range(4):
            for full in [True, False]:
                v = f[:, 0 if full else 360 : 1440]
                hit = v @ (v.T @ x)
                control = paid.launch(g, start, side)
                assert np.linalg.norm(control - v @ (v.T @ control)) < 1e-11
                # Keep every launch. The blank never leaves a record.
                z = np.column_stack([x, hit, x - hit, control])
                for layer in paid.p.layers(start):
                    z = g.layer(layer) @ z
                q = v.T @ z
                assert np.linalg.norm(q[:, :2] - q[:, 2:4] - q[:, 4:6]) < 1e-11
                assert abs(np.linalg.norm(q[:, -1]) - 1) < 1e-10
                a = read(hit)
                b = read(q[:, 2:4])
                marked = read(np.vstack([q[:, 2:4], q[:, 4:6]]))
                blank = read(q[:, :2])
                if full:
                    floor, cap, rise = (
                        (0.0077, 0.0098, 0.0068)
                        if side == "N"
                        else (0.0069, 0.0087, 0.0042)
                    )
                else:
                    floor, cap, rise = (
                        (0.0064, 0.0091, 0.0068)
                        if side == "N"
                        else (0.0054, 0.0074, 0.0038)
                    )
                exceeds(a, 0.016)
                exceeds(-a, -(0.033 if side == "N" else 0.028))
                exceeds(b, floor)
                exceeds(-b, -cap)
                exceeds(b - 0.28 * a, 0, 1.28 * ERR)
                exceeds(0.39 * a - b, 0, 1.39 * ERR)
                exceeds(marked - blank, rise, 2 * ERR)
            x = g.layer(paid.p.layers(start)[0]) @ x
        diag = np.diag(initial.conj().T @ x)
        assert np.linalg.norm(x - initial * diag / abs(diag)) < 2e-11
    assert old["layers"] == [list(r) for r in paid.p.layers(0)]
