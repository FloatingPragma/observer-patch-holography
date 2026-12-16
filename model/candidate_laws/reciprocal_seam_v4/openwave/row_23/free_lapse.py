"""Active exchange exposures on two resolutions of the 1235 guide."""

import json
from pathlib import Path

import numpy as np
from flint import fmpz_mat

from . import neutral_stress as stress

n = stress.nb
OUT = Path(__file__).with_suffix(".json")
# Pair (t,i) means link i,i+1 active from t to t+1, t=0 before B.
SLOTS = tuple((t, i) for t in range(-3, 2) for i in range(1, 6) if (i + t) % 2 == 0)
DEN = 596


def profiles(p):
    """All three components from one table of active gate derivatives."""

    def left(i, j):
        return (
            2 * p[-1, i],
            p[0, j] + 2 * p[1, i],
            2 * p[-3, i] + p[-2, j] - p[-1, i] + p[-1, 3],
        )

    q = np.stack(left(1, 2) + left(5, 4)[::-1])
    face = np.stack([p[-(i % 2), i] for i in range(1, 6)])
    h = (
        q
        - np.pad(face, ((0, 1),) + (face.ndim - 1) * ((0, 0),))
        - np.pad(face, ((1, 0),) + (face.ndim - 1) * ((0, 0),))
    )
    j = h[:-1] - h[1:]
    j[1::2] = 0
    return q, j, h


def modes():
    """The five-dimensional sum-zero subspace, using six coefficient slots."""
    x = np.array(n.WORDS) // 2 - 1
    z = np.diff(np.eye(6), axis=0)
    p = z[:, :, None] * z[:, None, :] / 2
    t = np.eye(6) - (1 + 1j) * p
    f = t[0] @ t[2] @ t[4] @ t[1] @ t[3]
    assert np.array_equal(n.P @ x, x @ p)
    assert np.array_equal(n.F @ x, x @ f)
    assert np.array_equal(x.T @ x, 24 * np.eye(6) - 4)
    # Six times the projection off constants and off differences within 234.
    k = 6 * np.eye(6) - 1
    k[1:4, 1:4] -= 6 * np.eye(3) - 2
    assert np.array_equal(k @ k, 6 * k)
    return x, p, t, f, k


def certificate():
    """An invariant minorant for every transported end effect."""
    _, p, t, f, k = modes()
    c = np.array(
        [
            [-126, -110 + 27j, -56 - 27j, 48 + 27j, 102 - 27j, 142],
            [-110 - 27j, -72, -6 - 27j, -2 + 27j, 88, 102 + 27j],
            [-56 + 27j, -6 + 27j, -18, 34, -2 - 27j, 48 - 27j],
        ]
    )
    c = np.vstack([c, c[::-1, ::-1]])
    assert np.array_equal(c, c.conj().T) and not np.any(c.sum(axis=0))
    assert np.array_equal(c @ f, f @ c)
    r = (f + f.conj().T) / 2
    for i, e in enumerate(p):
        if i % 2 == 0:
            e = n.pull(t[1] @ t[3], e)
        assert np.trace(r @ e) == (-0.25 if i in (0, 4) else -0.5)
        if i in (0, 4):
            assert np.trace(c @ e) == 11
    # 528 K - c kills constants. The first five coordinate vectors
    # complete that line to a basis. Use integer realification there.
    d = (88 * k - c)[:5, :5]
    a = np.block([[d.real, -d.imag], [d.imag, d.real]])
    assert np.array_equal(a, a.astype(int))
    minors = [int(fmpz_mat(a[:j, :j].astype(int).tolist()).det()) for j in range(1, 11)]
    assert min(minors) > 0
    return minors


def scaled_inputs():
    """Densities at cut zero times 30 DEN, all entries dyadic."""
    x, _, _, f, k = modes()
    r = (f + f.conj().T) / 2
    return {
        "A": 5 * x @ (8 * k + np.eye(6) - r) @ x.T,
        "B": 15 * x @ (np.eye(6) + r) @ x.T + 804 * np.ones((20, 20)),
    }


def inputs():
    return {k: v / (30 * DEN) for k, v in scaled_inputs().items()}


def effects():
    # The last layer at -3 and -1 preserves its active projectors.
    prefix = {-3: n.F.conj().T, -2: n.F.conj().T, -1: n.ID, 0: n.ID, 1: n.B}
    return {(t, i): n.pull(prefix[t], n.P[i - 1]) for t, i in SLOTS}


def forecast(p):
    """Odd rate at 56 after three writes from the central cut."""
    return (profiles(p)[0][2] - p[0, 2] + p[0, 4] - p[1, 3] + p[1, 5] - p[2, 4]) / 2


def report():
    active = effects()
    rank = n.flat([n.ID, *active.values()], 64).rank()
    assert rank == 1 + len(SLOTS)
    frames = profiles(active)
    for x, y in zip(frames, stress.frame(1), strict=True):
        assert np.array_equal(x, y)
    data = {
        "denominator": DEN,
        "rank_with_identity": rank,
        "slots": list(map(list, SLOTS)),
        "leading_minors": certificate(),
        "arms": {},
    }
    for name, rho in scaled_inputs().items():
        assert np.trace(rho) == 30 * DEN

        def mean(e):
            z = np.trace(e @ rho)
            assert z.imag == 0 and z.real % 30 == 0
            return int(z.real // 30)

        p = {a: mean(e) for a, e in active.items()}
        q, j, h = profiles(p)
        p[2, 4] = mean(n.pull(n.F, n.P[3]))
        held = mean(n.pull(n.B @ n.F, n.P[4]))
        assert forecast(p) == held
        data["arms"][name] = dict(
            rates=[p[a] for a in SLOTS],
            q=q.tolist(),
            J=j.tolist(),
            H=h.tolist(),
            left=int(sum(q[:3])),
            p45_2=p[2, 4],
            held_p56_3=held,
        )
    return data


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
