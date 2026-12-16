"""A commuting transfer polynomial and a measured first derivative on entry 1235."""

import json
from itertools import product
from pathlib import Path

from flint import fmpz_mat
import numpy as np

from . import neutral_balance as n

# Index links and slots from zero in code. Chronological folded walk.
LINKS = (0, 1, 2, 3, 4, 3, 2, 1, 0)
ACTIVE = (1, 3, 4, 6, 8)
RATES = (2, 1, 2, 1, 3, 2, 1, 2, 2)
PIVOT = (2, 13, 7, 5, 11, 10, 15, 4)
OUT = Path(__file__).with_suffix(".json")


def coefficients():
    """Trace a mathematical binary index through twelve linear factors in z=2x."""
    out = np.zeros((13, 20, 20), complex)
    for bit in (0, 4):
        words = [w for w in product((0, 4), repeat=7) if sum(w) == 12 + bit]
        idx = [words.index((bit, *w)) for w in n.WORDS]
        v = np.eye(len(words), dtype=complex)[:, idx][None]
        for direction in (1, -1):
            for i in range(1, 7)[::direction]:
                swap = [words.index((w[i], *w[1:i], w[0], *w[i + 1 :])) for w in words]
                shifted = 2 * v[:, swap] - 1j * direction * (-1) ** i * v
                v = np.pad(shifted, ((0, 1), (0, 0), (0, 0))) + np.pad(
                    1j * v, ((1, 0), (0, 0), (0, 0))
                )
        out += v[:, idx]
    return out


def certificate():
    coeff = coefficients()
    for a in coeff:
        assert np.array_equal(a @ coeff, coeff @ a)
    transfer = coeff.sum(0)
    slope = 2 * (np.arange(13) @ coeff.reshape(13, -1)).reshape(20, 20)
    gain, dgain = transfer[0].sum(), slope[0].sum()
    assert gain != 0 and np.array_equal(transfer, gain * n.F)
    assert np.array_equal(1j * (slope - dgain * n.F), gain * n.F @ n.Q)
    return gain, dgain


def parts():
    """Odd effects at each slot, pulled back to just before the first B."""
    y = n.ID
    ans = []
    for k, j in enumerate(LINKS):
        ans.append(n.pull(y, n.P[j]))
        if k in ACTIVE:
            y = n.T[j] @ y
    assert np.array_equal(y, n.F)
    return np.stack(ans)


def local(d):
    """Site slopes in terms of the nine elementary exchange derivatives."""
    a, b, c, e, f, g, h, i, j = d
    return np.stack(
        [2 * a, b + 2 * j, b + 2 * c, h + 2 * i - b + e, e + 2 * f, f + 2 * g - e]
    )


def rates(v):
    """One native or three native extras at one slot on one of two sweeps."""
    out = np.zeros((2, 9, 2, 20))
    for sweep, k, arm in product(range(2), range(9), range(2)):
        state = v
        for step, j in enumerate(LINKS * 2):
            turns = int(step % 9 in ACTIVE)
            if step == 9 * sweep + k:
                turns += 1 + 2 * arm
            for _ in range(turns):
                state = n.T[j] @ state
        out[sweep, k, arm] = (state.conj() * state).real
    return out


def slopes(table):
    return (table[:, :, 0] - table[:, :, 1]) / 2


def recover(v):
    p = slopes(rates(v))
    contrast = 256 * (p[1] - p[0]).T
    assert np.array_equal(contrast, contrast.round())
    block = contrast[list(PIVOT)].astype(int)
    sub = fmpz_mat(block[:, 1:].tolist())
    det = int(sub.det())
    tail = sub.solve(fmpz_mat((-2 * block[:, :1]).tolist()))
    solution = [2] + [int(tail[i, 0]) for i in range(8)]
    assert det and not np.any(contrast @ solution)
    return {"eight_by_nine": block.tolist(), "minor": det, "solution": solution}


def hold():
    v = n.ID[:, 0]
    first = np.array([w[0] == 4 for w in n.WORDS])
    table = rates(v) @ first
    s = slopes(table)
    guess = s[0] @ RATES - s[1, :8] @ RATES[:8] + table[1, 8, 1]
    return {
        "raw": table.tolist(),
        "predicted": guess,
        "held": table[1, 8, 0],
        "all": (s @ RATES).tolist(),
        "active_only": s[:, ACTIVE].sum(axis=1).tolist(),
        "no_end_correction": (s @ RATES - s[:, 8]).tolist(),
    }


def pressure(sign):
    v = (n.ID[:, 0] + sign * ((1 - 1j) * n.ID[:, 1] - 1j * n.ID[:, 5])) / 2
    return {
        "nine": (v.conj() @ parts() @ v).real.tolist(),
        "p34": (v.conj() @ n.P[2] @ v).real,
        "p23_after": ((n.F @ v).conj() @ n.P[1] @ (n.F @ v)).real,
    }


def modes():
    """Unnormalized integer launches in n.WORDS order."""
    a = np.array([2, -2, -1 - 1j, -1 - 1j, -1 - 1j, 2j, 1 + 1j, 2, 1 + 1j, -1 - 1j])
    b = np.array([1, -1, -1, 1, -1, -1, 1, -3, -1, -1])
    return np.ones(20), np.r_[a, a[::-1]], np.r_[b, -b[::-1]]


def timing():
    vectors = modes()
    for v, price, phase in zip(vectors, (0, 3, 4), (1, -1j, -1j)):
        assert np.array_equal(n.Q @ v, price * v)
        assert np.array_equal(n.F @ v, phase * v)
    zero, three, four = vectors
    yes = np.array([w[1] == 4 for w in n.WORDS])
    v = zero - 12 * three + 15 * four
    norm = int(np.vdot(v, v).real)
    hits = []
    for _ in range(5):
        hits.append(int(np.vdot(v[yes], v[yes]).real))
        v = n.F @ v
    return {"at_even_visits_0_to_8": hits, "denominator": norm}


def receipt():
    gain, dgain = certificate()
    assert np.array_equal(local(parts()).sum(axis=0), n.Q)
    return {
        "gain": [int(gain.real), int(gain.imag)],
        "dgain": [int(dgain.real), int(dgain.imag)],
        "pivot_words": ["".join(map(str, n.WORDS[i])) for i in PIVOT],
        "training_040440": recover(n.ID[:, 6]),
        "held_000444": hold(),
        "plus": pressure(1),
        "minus": pressure(-1),
        "timing": timing(),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
