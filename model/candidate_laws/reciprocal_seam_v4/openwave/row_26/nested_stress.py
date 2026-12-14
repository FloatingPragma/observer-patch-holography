"""Test one stress calibration on nested registers and a matched action control."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import history_entropy as h

src = h.h.family
OUT = Path(__file__).with_suffix(".json")
DEN = 200000
UNIT = 10**10
COEFF = (
    -78451712,
    -10515936,
    -14569904,
    925704,
    -3437220,
    601746,
    -285920,
    103942,
    52341,
    0,
    10349,
)


def direction(dim=3):
    """An unnormalized stationary contrast before (2) or after (3) chart averaging."""
    assert dim in (2, 3)
    _, (a, b) = src.o.model(dim)
    m = np.eye(dim**5) if dim == 2 else np.rint(2520 * src.o.mean_plane())
    terms = [m]
    for _ in range(5):
        m = 4 * b @ a @ m
        terms.extend((m + m.conj().T, (m - m.conj().T) / 1j))
    y = sum(c * v for c, v in zip(COEFF, terms, strict=True))
    if dim == 2:
        assert np.array_equal(y, 271488 * (y / 271488).round())
    return y / (271488 * (2520 if dim == 3 else 1))


def certify():
    """Exact integer traces in the two-colour plane at both visit origins."""
    y = direction(2)
    assert np.array_equal(y, y.round()) and np.vdot(y, y).real == 11040
    _, (a, b) = src.o.model(2)
    assert np.array_equal(b @ a @ y @ a.conj().T @ b.conj().T, y)
    for d in (y, 4 * a @ y @ a.conj().T):
        assert np.array_equal(d, d.round()) and np.trace(d) == 0
        for sites in [*combinations(range(5), 3), (0, 1, 2, 3), (1, 2, 3, 4)]:
            axes = sites + tuple(i for i in range(5) if i not in sites)
            ids = (
                np.arange(32)
                .reshape((2,) * 5)
                .transpose(axes)
                .reshape(2 ** len(sites), -1)
            )
            assert not sum(d[np.ix_(k, k)] for k in ids.T).any()
        swap = src.o.swaps(2)
        assert np.trace(d @ swap(0, 1) @ swap(3, 4)) == 0


def read():
    certify()
    states, (a, b) = src.inputs()
    ref = states["reference"]
    y = direction() / DEN
    odd = [(np.eye(243) - src.o.swaps(3)(i, i + 1)) / 2 for i in range(4)]
    logs = h.coefficients()
    s = src.o.patch.prepare()[0]

    def measure(rho):
        x, z = 3 - 4 * src.repeats(rho, (a, b))[[0, 2], 0]
        inner = src.branch_meter(rho)[1] @ src.o.patch.SPECTRUM
        r = h.h.signals(rho, (a, b))
        marked = odd[2] @ rho @ odd[2]
        u = a @ b @ a
        joint = np.trace(u @ marked @ u.conj().T @ odd[1]).real
        return np.array(
            [x, z, np.pi / 2 * (x + z), 2 * s * inner, r[h.STOPS] @ logs, r[4], joint]
        )

    base = measure(ref)
    trials = {
        "weak": states["one_percent"],
        "second": 0.99 * ref + 0.01 * states["second_harmonic"],
        "minus": ref - y,
        "plus": ref + y,
    }
    results = {
        name: np.rint(UNIT * (measure(state) - base)).astype(int).tolist()
        for name, state in trials.items()
    }
    return dict(
        inputs={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (h.h.OUT, h.OUT, src.OUT)
        },
        unit=UNIT,
        columns=[
            "x",
            "y",
            "duration_per_count",
            "middle_modular",
            "whole_modular",
            "R4",
            "odd_3_then_2",
        ],
        baseline=np.rint(UNIT * base).astype(int).tolist(),
        differences=results,
        repeat_gain_norm=float(abs(logs[1:]).sum()),
        measured_stress=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
