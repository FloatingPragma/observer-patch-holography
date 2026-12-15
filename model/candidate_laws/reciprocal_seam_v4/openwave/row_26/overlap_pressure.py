"""Recover the material signs by a common rotation and an overlapping zero test."""

from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import numpy as np
from . import moving_source as m, survey_kernel as s

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**10
ONE = np.eye(3)
EYE = np.eye(81)
REV = EYE.reshape((3,) * 8).transpose(3, 2, 1, 0, 4, 5, 6, 7).reshape(81, 81)
R = EYE.reshape((3,) * 8).transpose(1, 2, 0, 3, 4, 5, 6, 7).reshape(81, 81)
SETTINGS = tuple(product(range(3), repeat=2))


def common(j, k):
    z = np.exp(2j * np.pi / 3)
    g = np.roll(ONE, j, axis=0) * z ** (k * np.arange(3))
    return np.kron(np.kron(g, g), np.kron(g, ONE))


def scores(cut):
    u = m.e.labels(cut)
    return np.kron(u, ONE)


@lru_cache(maxsize=1)
def settings():
    """Pull back the terminal 432 zero detector to the 1234 register."""
    u = REV @ scores("B")[:, :30]
    rotated = np.array([common(j, k).conj().T @ u for j, k in SETTINGS])
    z = rotated @ rotated.conj().transpose(0, 2, 1)
    return np.stack(
        [
            np.linalg.matrix_power(R.T, h) @ z @ np.linalg.matrix_power(R, h)
            for h in range(3)
        ]
    )


def terminal(rho, cut, record=False):
    """Resolve both questions on a factor rho = x x† in 1234 order."""
    tol = len(EYE) * np.finfo(float).eps
    rho = np.asarray(rho, dtype=complex)
    if rho.shape != EYE.shape or not np.all(np.isfinite(rho)) or not np.allclose(
        rho, rho.conj().T, atol=tol, rtol=0
    ):
        raise ValueError("expected a finite Hermitian comparison")
    w, v = np.linalg.eigh(rho)
    if w[0] < -tol or abs(w.sum() - 1) > 1e-8:
        raise ValueError("expected a positive comparison of trace one")
    x = v * np.sqrt(np.maximum(w, 0))
    # Score on a separate copy before the optional band record.
    u = scores(cut)
    f = (abs(u.conj().T @ x) ** 2).sum(1).reshape(27, 3).sum(1)
    if record:
        low = u[:, :54] @ u[:, :54].conj().T
        x = np.hstack((low @ x, (EYE - low) @ x))
    # A trace contraction can cancel to a negative number at a dark port.
    passed = settings() @ x
    hit = (abs(passed) ** 2).sum(axis=(-2, -1))
    miss = (abs(x - passed) ** 2).sum(axis=(-2, -1))
    flags = hit / (hit + miss)
    return np.add.reduceat(f, [0, 10, 18, 26]), flags


def decode(f, flags, cut):
    """Input the four sector probabilities and three sets of nine zero rates."""
    f = np.asarray(f, dtype=float)
    flags = np.asarray(flags, dtype=float)
    if (
        f.shape != (4,)
        or flags.shape != (3, 9)
        or not np.all(np.isfinite(f))
        or not np.all(np.isfinite(flags))
        or min(f.min(), flags.min()) < 0
        or flags.max() > 1
        or abs(f.sum() - 1) > 1e-8
        or cut not in ("A", "B")
    ):
        raise ValueError("invalid sector, setting probabilities or origin")
    central, far, near = 1 - 9 * flags.mean(1) / 5
    d = (f[2] - f[1]) * np.sqrt(3) / 2
    turn = far + d
    return np.array([f @ m.e.VALUES, turn, central, far, near])


def pair(rho, cut, record=False):
    return [terminal(r, cut, record) for r in (rho, REV @ rho @ REV.T)]


def marker(sign, t):
    # Contract both discarded ends of an actual six-place preparation.
    x = m.act.launch(sign)
    for i in range(t):
        for j in range(i % 2, 5, 2):
            x = m.act.turn(x, j)
    z = np.zeros(729, complex)
    z[3 ** np.arange(5, -1, -1)] = x
    y = z.reshape(3, 81, 3).transpose(1, 0, 2).reshape(81, 9)
    return y @ y.conj().T


def pack(x):
    return np.rint(np.asarray(x) * SCALE).astype(np.int64).tolist()


def report():
    def entry(rho, cut, record=False):
        return [dict(f=pack(f), zero=pack(w)) for f, w in pair(rho, cut, record)]

    r = s.full_reference("B")
    return dict(
        level=4,
        manifest_sha256=m.act.MANIFEST,
        seed=2026120113,
        scale=SCALE,
        settings=SETTINGS,
        reference=entry(r, "B"),
        early=entry(r, "B", True),
        pulse=[
            [entry(marker(sign, t), "BA"[t % 2]) for t in range(5)] for sign in (1, -1)
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
