"""Same-input reversal and fixed-division bridge witnesses."""

from pathlib import Path
import json

import numpy as np

from . import steady_bridge as b

DATA = json.loads(Path(b.__file__).with_suffix(".json").read_bytes())
ROWS = DATA["divisions"]
ERR = 1e-6


def test_replay_and_minima():
    b.verify(b.read(), DATA)
    minima = np.array([r["minima"] for r in ROWS]) / b.UNIT
    assert np.all(minima.sum(axis=1) - 2 * ERR > [4.28404, 4.10503, 4.28404])


def test_reversal():
    a, z, other = [r["mean"] for r in ROWS]
    both = a.keys() & z.keys() & other.keys()
    assert len(both) == 16
    assert all(
        32 * (z[k] - max(a[k], other[k])) / b.UNIT - 64 * ERR > 0.545 for k in both
    )
    x, y = b.CASES
    assert 32 * (a[y] - a[x]) / b.UNIT - 64 * ERR > 0.541
    assert 32 * (z[x] - z[y]) / b.UNIT - 64 * ERR > 0.149
    assert 32 * (z[x] - a[x]) / b.UNIT - 64 * ERR > 0.628


def test_bridge():
    def quadrature(ports):
        a, c = np.asarray(ports).reshape(2, 2, 2) / b.UNIT
        return 16 * (a[:, 0] - a[:, 1] - c[:, 0] + c[:, 1])

    for r, j, bound in zip(ROWS, (1, 0, 1), (0.0399, 0.0165, 0.0644), strict=True):
        assert np.max(np.abs(quadrature(r["isolated"]))) < 1e-8
        assert abs(quadrature(r["joined"])[j]) - 64 * ERR > bound
