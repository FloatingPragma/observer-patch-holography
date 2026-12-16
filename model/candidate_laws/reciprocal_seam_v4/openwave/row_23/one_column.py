"""One launch identifies the Q-moment-preserving channel on the neutral 20-word code."""

import json
from pathlib import Path

import numpy as np
from flint import fmpz_mat

from . import neutral_balance as n

OUT = Path(__file__).with_suffix(".json")
A, B, C = n.ID[:, [2, 3, 6]].T
X = ((1 + 1j) * B + (1 - 1j) * C) / 2
Y = ((1 + 1j) * A + (1 - 1j) * B) / 2


def real(z):
    doubled = np.block([[z.real, -z.imag], [z.imag, z.real]])
    assert np.array_equal(doubled, doubled.round())
    return fmpz_mat(doubled.astype(int).tolist())


def orbit(h, w):
    v = real(2 * w[:, None])
    columns = []
    for _ in range(20):
        columns.append(v.tolist())
        v = h * v
    return fmpz_mat([[c[i][j] for j in range(2) for c in columns] for i in range(40)])


def traces(h):
    values = []
    z = fmpz_mat(np.eye(40, dtype=int).tolist())
    for _ in range(39):
        values.append(sum(z[j, j] for j in range(20)))
        z = h * z
    return values


def exact():
    h = real(4 * n.Q)
    x = orbit(h, X)
    ref = x.transpose() * x
    assert x.rank() == 40
    # Certify ||D||_HS² ≤ 128 ||Dx||² for every polynomial D in Q.
    values = traces(h)
    g = [[32 * ref[i, j] - values[i + j] for j in range(20)] for i in range(20)]
    assert all(fmpz_mat([r[:k] for r in g[:k]]).det() > 0 for k in range(1, 21))
    inv = x.inv()
    out = []
    for v in (Y, B):
        t = orbit(h, v)
        assert t.transpose() * t == ref
        out.append(t * inv)
    return out


def at(w, v):
    amps = w * real(2 * v[:, None])
    return (
        sum(
            amps[j, 0] ** 2 + amps[j + 20, 0] ** 2
            for j, t in enumerate(n.WORDS)
            if t[-1] == 4
        )
        / 4
    )


def ordinary():
    """Two preparations, one site, no terminal analyser."""
    h = real(4 * n.Q)
    hit = np.array(n.WORDS)[:, 2] == 4
    p = real(np.diag(hit.astype(float)))
    trial = []
    z = np.eye(20, dtype=complex)[:, 13]
    for j in (1, 2):
        x = n.T[j] @ z
        y = n.F @ x
        assert not y[hit].any()
        trial.append((x, y))
    # Outgoing vectors have quarter-integral components.
    gram = fmpz_mat(40, 40)
    for _, y in trial:
        t = p * orbit(h, 2 * y)
        gram += t.transpose() * t
    assert gram.rank() == 38
    ids = [i for i in range(40) if i % 20]
    tr = traces(h)
    lower = [
        [
            20 * 256 * gram[i, j]
            - (20 * tr[i % 20 + j % 20] - tr[i % 20] * tr[j % 20])
            * (i // 20 == j // 20)
            for j in ids
        ]
        for i in ids
    ]
    assert all(fmpz_mat([row[:k] for row in lower[:k]]).det() > 0 for k in range(1, 39))
    return [float(np.vdot((n.F @ y)[hit], (n.F @ y)[hit]).real) for _, y in trial]


def clock():
    # Integer probes v3 and v4 in ascending word order, also in fold_action.
    a = np.array([2, -2, -1 - 1j, -1 - 1j, -1 - 1j, 2j, 1 + 1j, 2, 1 + 1j, -1 - 1j])
    b = np.array([1, -1, -1, 1, -1, -1, 1, -3, -1, -1])
    z = np.stack([np.r_[a, a[::-1]], np.r_[b, -b[::-1]]])
    assert np.array_equal(n.F @ z.T, -1j * z.T)
    assert real(32 * (n.F + 1j * n.ID)).rank() == 36
    assert np.array_equal(z.conj() @ z.T, np.diag([56, 36]))
    effect = n.pull(n.T[0], np.diag(np.array(n.WORDS)[:, 1] / 4))
    assert np.array_equal(z.conj() @ effect @ z.T, np.diag([28, 18]))
    assert np.array_equal(z.conj() @ n.pull(n.B, effect) @ z.T, [[28, -8], [-8, 18]])
    return z


def receipt():
    first, second = exact()
    assert 32 * first == real(32 * n.F)
    assert np.array_equal(n.B @ X, B) and np.array_equal(n.F @ X, Y)
    assert X.conj() @ n.Q @ X == 4
    assert X.conj() @ n.Q @ n.Q @ X == 22
    rates = (n.F @ X).real ** 2 + (n.F @ X).imag ** 2
    v3, v4 = clock()
    phases = {}
    for sign, word in zip(("+", "-"), (v3 + v4, v3 - v4)):
        hits = [
            (n.T[0] @ u)[np.array(n.WORDS)[:, 1] == 4]
            for u in (word, n.B @ word, n.F @ word)
        ]
        phases[sign] = [int(np.vdot(v, v).real) for v in hits]
    return {
        "holder_3_at_four_after_zero_at_two": ordinary(),
        "prefix_and_last_split": {"004404": float(rates[2]), "004440": float(rates[3])},
        "last_at_second_sweep_from_x": {
            "first": str(at(first, Y)),
            "second": str(at(second, B)),
        },
        "last_after_one_from_sharp_004440": {
            "first": str(at(first, B)),
            "second": str(at(second, B)),
        },
        "after_12_analyser_out_of_92": phases,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
