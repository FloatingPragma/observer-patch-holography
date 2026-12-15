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


def _born_rates(values):
    """Remove only roundoff at the endpoints of a simulated probability."""
    tol = 64 * np.finfo(float).eps
    if not np.all((values >= -tol) & (values <= 1 + tol)):
        raise ValueError("projected probability outside [0, 1]")
    return np.clip(values, 0.0, 1.0)


def terminal(rho, cut, record=False):
    # rho is the comparison on the four interior trits, in 1234 order.
    # Return the binned score before the rotation, on independent copies.
    u = scores(cut)
    f = (u.conj().T @ rho @ u).diagonal().real.reshape(27, 3).sum(1)
    if record:
        low = u[:, :54] @ u[:, :54].conj().T
        high = EYE - low
        rho = low @ rho @ low + high @ rho @ high
    # Zero counts are real. Complex contraction keeps all coherences.
    flags = np.einsum("hkij,ji->hk", settings(), rho).real
    return _born_rates(np.add.reduceat(f, [0, 10, 18, 26])), _born_rates(flags)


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
