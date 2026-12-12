"""Resolve Level 1 modes before rounding detector grids or taking long powers."""

from mpmath import mp
import numpy as np


def resolve(f):
    """Use the field's own area and incidence matrix, with one null mode."""
    with mp.workdps(40):
        b = mp.matrix(f.c.tolist())
        for j, area in enumerate(f.area):
            b[:, j] /= mp.sqrt(float(area))
        values, vectors = mp.eigsy(b.T * b)
        assert abs(values[0]) < mp.mpf("1e-35")
        k = list(values)[1:]
        assert len(k) == 26 and min(k) > 0
        nu = [mp.sqrt(x * (1 - x / 36)) for x in k]
        unit = [mp.mpc(1 - x / 18, -y / 3) for x, y in zip(k, nu)]
        u = b * vectors[:, 1:]
        field = u * mp.diag([mp.sqrt(9 / y) for y in nu])
        write = mp.diag([
            (y - mp.j * x / 6) / (x * mp.sqrt(36 * y)) for x, y in zip(k, nu)
        ]) * u.T
        # The sign of a real mode is a joint choice on the two instruments.
        electric = np.array(field.tolist(), float)
        current = np.array(write.tolist(), complex)
        np.testing.assert_allclose(abs(f.field), abs(electric), atol=1e-11, rtol=0)
        np.testing.assert_allclose(abs(f.write), abs(current), atol=1e-12, rtol=0)
        np.testing.assert_allclose(f.phase, np.array(unit, complex), atol=1e-13, rtol=0)
        f.k = np.array(k, float)
        f.nu = np.array(nu, float)
        f.v = np.array(vectors[:, 1:].tolist(), float)
        f.u = np.array(u.tolist(), float)
        f.phase = np.array(unit, complex)
        f.angles = np.array([mp.arg(z) for z in unit], float)
        f.unit, f.field, f.write = unit, electric, current
    return f


def powers(f, n):
    with mp.workdps(40):
        return np.array([complex(z ** int(n)) for z in f.unit])
