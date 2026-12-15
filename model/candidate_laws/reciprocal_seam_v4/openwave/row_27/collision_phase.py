"""Read a contact phase and a separated odd probability from the same trials."""

import json
from functools import lru_cache
from itertools import permutations
from pathlib import Path

import numpy as np

from ..row_19 import shared_pointer as pointer
from ..row_26 import joint_regions as jr, mechanical_wall as wall
from ..row_26 import one_visit, six_radii as s

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
STEP = 1 / 512
ROOT = np.eye(3)
GRID = np.arange(27).reshape(3, 3, 3)
FLIP = np.eye(27)[GRID.swapaxes(0, 1).ravel()]
SWAP = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
CONTACTS = (
    (0, 1, 2),
    (2, 1, 3),
    (2, 3, 1),
    (3, 4, 2),
    (5, 4, 3),
    (1, 2, 3),
    (4, 3, 2),
    (3, 2, 1),
)


def patches():
    # Each variant is a fresh preparation of the same six holders.
    ref = jr.prepare(6)
    yield "reference", ref
    ids = 3 ** np.arange(5, -1, -1)
    for name, rho in s.launches():
        if name == "dephased":
            continue
        trial = ref.copy()
        trial[np.ix_(ids, ids)] += STEP * (rho - np.eye(6) / 6)
        yield name, trial
    for name, sign in (("sum", 1), ("difference", -1)):
        yield name, pointer.pointer(ref, wall.WORDS, (1, 3), sign)[1]


def sign(a, b):
    # Outcomes are +1, -1, 0. Keep the unused colour with weight zero.
    x = np.outer(a, b.conj())
    return x + x.conj().T, 1j * (x.conj().T - x)


@lru_cache(maxsize=None)
def settings():
    # A detector returns signed products XX, YY, YX, XY, each on fresh copies.
    result = []
    for basis in one_visit.bases():
        for x, y in permutations(basis.T, 2):
            xx, yy = sign(x, y)
            axes = [
                np.kron(left, r) for left, r in ((xx, xx), (yy, yy), (yy, xx), (xx, yy))
            ]
            # Use spectral projections to retain both signs and the zero outcome.
            effects = []
            for op in axes:
                sq = op @ op
                effects.append([(sq - op) / 2, np.eye(9) - sq, (sq + op) / 2])
            result.append((x, y, np.array(effects)))
    return result


def read(rho, theta=np.pi / 4):
    """The sender is re-prepared in x or y. rho is the remaining j,k marginal."""
    u = np.exp(-1j * theta) * (np.cos(theta) * np.eye(27) + 1j * np.sin(theta) * FLIP)
    rates = np.zeros((2, 4, 3))
    for x, y, effects in settings():
        for h, v in enumerate((x, y)):
            insert = np.kron(v[:, None], np.eye(9))
            # Keep the launch letter at the sender. Every miss is a zero.
            contraction = insert.conj().T @ u @ insert
            final = contraction @ rho @ contraction.conj().T
            rates[h] += np.einsum("abij,ji->ab", effects, final).real
            rates[h, :, 1] += 1 - np.trace(final).real
    rates /= len(settings())
    assert rates.min() > -1e-13 and np.max(abs(rates.sum(2) - 1)) < 1e-13
    return rates


def fringes(rates):
    xx, yy, yx, xy = (rates[:, :, 2] - rates[:, :, 0]).T
    return (xx + yy + 1j * (yx - xy)) / 4


def recover(rates):
    x, y = fringes(rates)
    if abs(x) < 1e-10:
        raise ValueError("No phase reference on this pair")
    ratio = y / x
    # The two branches predict x+y real. The absolute odd rate uses that
    # normalization, which needs the registered equal-letter and exchange rules.
    if abs(1 + ratio) < 1e-10:
        raise ValueError("No transmitted reference")
    return np.angle(ratio), 1 / 3 - 4 * ((x + y).real / (1 + ratio.real))


def other(i, j, k):
    # Other partner of k in the chosen active layer, or None for a wait.
    for h in range(min(i, j) % 2, 5, 2):
        if k in (h, h + 1):
            return 2 * h + 1 - k
    return None


def live(rho, i, j, k):
    # No reversal on k's simultaneous contact in the held comparison.
    mate = other(i, j, k)
    if mate is None:
        return jr.marginal(rho, (j, k))
    r = jr.marginal(rho, (j, k, mate))
    u = np.kron(ROOT, (np.eye(9) + 1j * SWAP) / (1 + 1j))
    final = u @ r @ u.conj().T
    return np.trace(final.reshape(9, 3, 9, 3), axis1=1, axis2=3)


def pack(x):
    return np.rint(np.asarray(x) * UNIT).astype(int).tolist()


def trial(rho, i, j, k):
    pair = jr.marginal(rho, (j, k))
    standard = read(pair)
    raw = read(live(rho, i, j, k))
    return dict(
        sites=[i, j, k],
        other=other(i, j, k),
        restored=pack(standard),
        live=pack(raw),
        phase_odd=pack(recover(standard)),
        live_phase_odd=pack(recover(raw)),
    )


def native_odd(rates):
    """Use the separately checked native phase even on a blind input."""
    return 1 / 3 - 4 * sum(fringes(rates)).real


def pressure(rho):
    # Two launches into opposite ends of the four-holder segment give
    # the two rotated odd frequencies. A fresh contact supplies the last.
    out = {}
    for label, a, b, external in (("A", 1, 2, 4), ("B", 3, 2, 0)):
        mate = 3 if a == 1 else 1
        p = jr.marginal(rho, (a, b))
        m = np.vdot(pointer.BASIS_EFFECT, p).real
        d = 1 - 2 * m
        left = native_odd(read(live(rho, a, b, mate)))
        right = native_odd(read(live(rho, external, mate, b)))
        score = d + 2 * right
        stress = left + right - d
        out[label] = pack([m, left, right, score, stress])
    return out


def report():
    controls = {}
    ref = jr.marginal(jr.prepare(6), (1, 3))
    for name, angle in (("reverse", -np.pi / 4), ("short", np.pi / 6), ("idle", 0)):
        rates = read(ref, angle)
        controls[name] = dict(rates=pack(rates), phase_odd=pack(recover(rates)))
    return dict(
        chart=json.loads(jr.OUT.read_bytes())["chart"],
        units_per_one=UNIT,
        step_denominator=512,
        axes=["sender x,y", "XX,YY,YX,XY", "minus,zero,plus"],
        arms={name: [trial(r, *c) for c in CONTACTS] for name, r in patches()},
        central_controls=controls,
        columns_290=["match", "other_turned", "own_turned", "score", "pressure"],
        at_290={name: pressure(r) for name, r in patches()},
        blind=pack(read(np.eye(9) / 9)),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
