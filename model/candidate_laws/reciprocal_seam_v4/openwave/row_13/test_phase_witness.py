"""Check the compressed effects against direct complex arithmetic and bad references."""

import json
from pathlib import Path
import numpy as np
import pytest

from . import phase_witness as a


def test_receipt_and_shorter_horizon():
    assert a.read() == json.loads(Path(a.__file__).with_suffix(".json").read_text())


def test_ports_and_reference():
    ports = json.loads(a.SOURCE.read_text())["sweep_ports"]
    x, y = (2 * np.asarray(ports) / a.UNIT - 1).transpose(1, 0, 2, 3)
    z = x + 1j * y
    b, c = a.calibrated(ports)
    for phase, block in [(1, 0), (-1j, 1)]:
        w = phase * z
        np.testing.assert_allclose(
            (w + w.conj().transpose(0, 2, 1)) / 2,
            (b[block::2] + 1j * c[block::2]) / (2 * a.UNIT),
            rtol=0,
            atol=3e-16,
        )

    data = json.loads(Path(a.__file__).with_suffix(".json").read_text())
    for key, u, v in [
        ("compact_split", a.C, a.D),
        ("compact_split_long", a.C, a.D),
        ("neutral_positive", a.N, a.P),
    ]:
        row = data[key]
        w = np.asarray(row["weights"])
        d = (w[::2] - 1j * w[1::2]) / np.abs(w).sum()
        for origin in [1, 1j]:
            t = np.einsum(
                "i,ijk->jk", d * origin ** np.arange(1, len(d) + 1), z[: len(d)]
            )
            h = (t + t.conj().T) / 2
            lo, hi = np.linalg.eigvalsh(h[u, u])[0], np.linalg.eigvalsh(h[v, v])[-1]
            if origin == 1:
                floor, ceiling = np.array(row["nominal_lower_upper"]) / a.UNIT
                assert lo > floor > ceiling > hi
            else:
                assert lo - hi < -0.006

    with pytest.raises(AssertionError):
        a.score(
            a.calibrated(np.full_like(ports, a.UNIT // 2)),
            (a.C, a.D),
            a.SHORT,
            34433,
            34238,
        )
