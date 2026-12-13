"""Finite Gram tests on aligned cut responses. Integer arithmetic after readout."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import nine_scale as cal

UNIT = 10**9
SHORT = np.array([1, 2, 6, 0, 0, -2, -4, 0])
P_WEIGHTS = np.array([9, -12, 9, -4, 1])
N_WEIGHTS = np.array([17, -24, 21, -12, 4])


def aligned(raw, parity):
    """Use only recorded orientations. Fill transposes by the tested reciprocity."""
    a = np.asarray(raw)
    assert a.shape == (4, 20, 8, 8) and a.dtype.kind == "i"
    entries = {}
    for start in range(4):
        for elapsed in range(1, 21):
            dt = cal.clock(start + elapsed)[:, None] - cal.clock(start)
            for i in range(parity, 8, 2):
                for j in range(parity, 8, 2):
                    lag = dt[i, j] // 2
                    if 1 <= lag <= 5:
                        key = lag, min(i, j) // 2, max(i, j) // 2
                        value = int(a[start, elapsed - 1, i, j])
                        assert value == entries.setdefault(key, value)
    return np.array(
        [
            [[entries[k, min(i, j), max(i, j)] for j in range(4)] for i in range(4)]
            for k in range(1, 6)
        ]
    )


def blocks(r):
    a, b, c, d, e = r
    gram = np.block([[a, b, c], [b, a + c, b + d], [c, b + d, a + c + e]])
    shifted = np.block([[b, a + c], [a + c, 2 * b + d]])
    return gram, shifted


def positive(mat):
    """Sylvester criterion by fraction-free elimination. No eigensolver."""
    assert np.array_equal(mat, mat.T)
    a = mat.astype(object)
    previous = 1
    while a.size:
        pivot = a[0, 0]
        if pivot <= 0:
            return False
        a = (a[1:, 1:] * pivot - a[1:, :1] * a[:1, 1:]) // previous
        previous = pivot
    return True


def panel(raw, parity):
    r = aligned(raw, parity)
    g, h = blocks(r)
    broad = np.array([1, 2, 3, 1] if not parity else [1, 3, 2, 1])
    pair = np.array([0, 1, 2, 0])
    return dict(
        short=int(SHORT @ g[:8, :8] @ SHORT),
        pair=(pair @ r @ pair).tolist(),
        pair_score=int(P_WEIGHTS @ (pair @ r @ pair)),
        broad=(broad @ r @ broad).tolist(),
        broad_score=int(N_WEIGHTS @ (broad @ r @ broad)),
        stable_prefix=[
            all(positive(2 * g[:k, :k] + s * h[:k, :k]) for s in (1, -1))
            for k in (4, 8)
        ],
        positive_grams=[positive(g[:k, :k]) for k in (4, 8, 12)],
    )


def read(mounted=False):
    raw = Path(cal.__file__).with_suffix(".json").read_bytes()
    data = json.loads(raw)
    assert UNIT == data["unit"]
    assert all(data[k] == v for k, v in cal.s.wiring(mounted).items())
    return dict(
        manifest=data["manifest"],
        nine_scale_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        **{
            name: [panel(data[name]["response"], p) for p in (0, 1)]
            for name in ("N", "P")
        },
    )


if __name__ == "__main__":
    cal.s.p.e.cli(read, __file__)
