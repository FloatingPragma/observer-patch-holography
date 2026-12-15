"""A common set of seven detector settings and conditional exterior completions."""

import json
from math import prod
from pathlib import Path

import numpy as np

from . import guide_balance as balance
from . import guide_entropy as g

OUT = Path(__file__).with_suffix(".json")
NAMES = balance.ALL
GROUPS = g.groups()
MAXIMAL = ("ABCF", "BCD", "CDEG")
PHASES = np.array([1, 1, 1j, 1, 1, 1, 1])
PAIRS = ("AC", "AF", "BC", "BD", "BF", "CG")
QUIET = np.ones((7, 7)) / 7
REFERENCE = 0.7 * QUIET + 0.3 * np.eye(7) / 7


def raw(rho, phases=PHASES):
    """Product rays (|1> + sign_i exp(i theta_i) |2>)/sqrt(2)."""
    w = g.SIGNS * phases
    return np.einsum("si,...ij,sj->...s", w.conj(), rho, w).real / 128


def label(word, group):
    parent = next(p for p in MAXIMAL if set(group) <= set(p))
    r = dict(zip(NAMES, word, strict=True))
    inside = tuple(r[k] for k in group)
    extra = tuple(r[k] for k in parent if k not in group)
    x = tuple(r[k] for k in parent if k != "C")
    other = tuple(r[k] for k in "AFEGDB" if k not in parent)
    if len(x) == 3:
        code = prod(other) if len(set(x)) == 1 else 0
    elif x[0] != x[1]:
        code = prod(other[:3])
    else:
        code = next(
            (a for a, b in zip(other[::2], other[1::2], strict=True) if a != b), 0
        )
    return inside + extra + (code,)


def codes(group):
    values = [label(word, group) for word in g.SIGNS]
    _, bins = np.unique(values, axis=0, return_inverse=True)
    labels = sorted(set(values))
    inside = [
        int("".join("1" if a == 1 else "0" for a in row[: len(group)]), 2)
        for row in labels
    ]
    return bins.ravel(), np.bincount(inside)


def held():
    f = balance.a.F
    m = (np.eye(7) - f) @ (np.eye(7) - 1j * f - f @ f)
    return m @ m.conj().T / 9


def transfers():
    return np.concatenate(
        (
            balance.directions() / 7,
            (held() - QUIET)[None],
            (balance.still_map()[1][1] - QUIET)[None],
        )
    )


def slopes(t):
    u = balance.f.propagator(balance.a.LAYERS, 5, t)
    rates = raw(u @ transfers() @ u.conj().T)
    ds = np.stack(
        [-g.local(rates, h) @ np.log(g.local(raw(REFERENCE), h)) for h in GROUPS]
    )
    return rates, ds


def compare(rates):
    signs = g.SIGNS
    products = [signs[:, NAMES.index(i)] * signs[:, NAMES.index(j)] for i, j in PAIRS]
    return np.stack([np.ones(len(signs)), *products]) @ rates.T


def local_decoder(t):
    """Normalization followed by six local products. Steady inputs only."""
    u = balance.f.propagator(balance.a.LAYERS, 5, t)
    _, modes, _ = balance.still_map()
    return np.linalg.inv(compare(raw(u @ modes @ u.conj().T)))


def receipt():
    costs, _, decoder = balance.still_map()
    six = balance.simulate(held(), [(8, h) for h in balance.STILL])
    return dict(
        manifest_sha256=balance.a.DATA["manifest_sha256"],
        letters=NAMES,
        groups=GROUPS,
        reference_over_320=np.rint(320 * raw(REFERENCE)).astype(int).tolist(),
        label_by_group=[codes(h)[0].tolist() for h in GROUPS],
        dimensions=[codes(h)[1].tolist() for h in GROUPS],
        slope_order=["X/7", "Y/7", "held minus quiet", "mode one minus quiet"],
        scale=g.SCALE,
        slopes_5=g.pack(slopes(5)[0]),
        bulk={str(t): g.pack(slopes(t)[1]) for t in range(5, 9)},
        held_readers=list(balance.STILL),
        held_rates=g.pack(six),
        held_mean=g.pack(costs @ decoder @ np.r_[1, six]),
        local_products=list(PAIRS),
        local_mean_coefficients={
            str(t): g.pack(costs @ local_decoder(t)) for t in range(5, 9)
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt()) + "\n")
