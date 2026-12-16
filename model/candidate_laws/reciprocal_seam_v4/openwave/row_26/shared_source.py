"""Six recorded labels and one shared parity comparison on a fresh copy."""

from functools import cache
from itertools import combinations
import json
from math import log
from pathlib import Path

from flint import fmpq_mat, fmpz_mat
import numpy as np

from ..row_23.neutral_balance import (
    B,
    F,
    ID,
    P,
    Q,
    WORDS,
    flat,
    pull,
    steady_basis,
    swap,
)
from .local_price import histories
from .crossing_bit import launch_directions

OUT = Path(__file__).with_suffix(".json")
SITES = (2, 3, 4, 5)
SHORT = (0, 1, 2, 3, 4, 6)
READS = (0, 1, 3, 4, 5, 7)
R = ID[::-1]
TRIPLE = pull(B, swap(0) @ swap(2) @ swap(4))
YES = (ID + TRIPLE) / 2
SCALE = 2**28


@cache
def basis():
    return steady_basis()[0]


def panel(site):
    return np.concatenate([histories(site, READS), YES[None]])


@cache
def inverse(site):
    d = basis()
    m = flat(panel(site), SCALE) * d.transpose()
    gram = m.transpose() * m
    assert gram.rank() == 22
    # Exact left inverse. First map the observed string probabilities and
    # parity yes rate to coordinates, then synthesize the prediction table.
    u = fmpq_mat(gram).solve(fmpq_mat(m.transpose())) * SCALE
    assert u * m == fmpq_mat(np.eye(22, dtype=int).tolist()) * SCALE
    norms = u.transpose() * fmpq_mat(d * d.transpose()) * u
    assert all(norms[i, i] < 79**2 for i in range(65))
    recon = fmpq_mat(d.transpose()) * u
    return np.asarray([[float(x) for x in line] for line in recon.tolist()])


def recover(site, probs):
    v = (inverse(site) @ probs).reshape(2, 20, 20)
    return v[0] + 1j * v[1]


def entropy(a):
    vals = np.linalg.eigvalsh(a)
    assert vals[0] > -1e-10
    return -sum(float(y) * log(float(y)) for y in vals if y > 1e-10)


def ranks(site):
    d = basis()
    e = panel(site)
    assert np.max(abs(np.einsum("aij,ji->a", e[:-1], R))) == 0
    observed = flat(e[:-1], SCALE) * d.transpose()
    assert observed.rank() == 21
    assert (flat(e, SCALE) * d.transpose()).rank() == 22
    # The even subspace needs 19 rows before adding the triple.
    w = np.array(d.tolist(), int).reshape(-1, 2, 20, 20)
    even = w + w[:, :, ::-1, ::-1]

    assert fmpz_mat(even.reshape(22, -1).tolist()).rank() == 20
    assert (flat(histories(site, SHORT), SCALE) * d.transpose()).rank() == 21
    full = histories(site, range(6))
    early = (flat(full, SCALE) * d.transpose()).rank()
    width = np.linalg.norm(inverse(site), axis=0)
    return dict(
        site=site,
        rank=21,
        with_sign=22,
        consecutive=early,
        norm_allowance=int(np.ceil(max(width))),
    )


def check():
    assert np.array_equal(R @ R, ID) and np.array_equal(F @ R, R @ F)
    assert [tuple(4 - a for a in w) for w in WORDS] == WORDS[::-1]
    for j in range(6):
        for proj in (0, 4):
            p = np.diag([int(w[j] == proj) for w in WORDS])
            assert not np.any(p @ R @ p)
    for x in P:
        assert not np.any(x @ R - R @ x)
    assert np.vdot(Q, R) == 0
    assert all(np.vdot(x, R) == 0 for x in P)
    for n in range(4):
        for selected in combinations((0, 2, 4), n):
            op = ID
            for i in selected:
                op = swap(i) @ op
            assert np.vdot(op, R) == (8 if n == 3 else 0)
    assert np.trace(TRIPLE) == 0 and np.vdot(TRIPLE, R) == 8


def isospectral(delta):
    """Same sorted spectrum, prescribed stationary difference. Here D has simple spectrum."""
    lam, v = np.linalg.eigh(delta)
    assert np.min(np.diff(lam)) > 1e-7
    assert np.sqrt(20) * np.linalg.norm(delta) / 2 < 1 / 20
    prefix = np.r_[0, np.cumsum(lam[:-1])]
    p = 1 / 20 + prefix - prefix.mean()
    assert np.min(p) > 0
    x, y = [(v * weights) @ v.conj().T for weights in (p, np.roll(p, -1))]
    for a in (x, y):
        assert np.max(abs(F @ a - a @ F)) < 1e-12 and abs(a.trace() - 1) < 1e-13
    assert np.max(abs(y - x - delta)) < 1e-13
    assert abs(entropy(x) - entropy(y)) < 1e-13
    assert abs(np.vdot(Q, y - x) - 1 / 1024) < 1e-13
    return x, y


def experiments():
    launches = launch_directions()
    arms = {
        "uniform": ID / 20,
        "half": (ID + R / 2) / 20,
        "even": (ID + R) / 20,
        "odd": (ID - R) / 20,
        "F": ID / 20 + launches["F"] / 4096,
        "R": ID / 20 + launches["R"] / 4096,
        "Z+N": ID / 20 + launches["Z+N"] / 4096,
    }
    for letter in ("F", "R"):
        x, y = isospectral(launches[letter] / 2048)
        arms.update(
            {letter + "_same_spectrum_low": x, letter + "_same_spectrum_high": y}
        )
    held = histories(1, (0, 2, 4, 8))
    samples = {}
    for k, x in arms.items():
        obs = {}
        for site in SITES:
            probs = np.einsum("aij,ji->a", panel(site), x).real
            y = recover(site, probs)
            assert np.linalg.norm(y - x) < 1e-10
            pred = np.einsum("aij,ji->a", held, y)
            assert np.max(abs(pred - np.einsum("aij,ji->a", held, x))) < 1e-11
            obs[str(site)] = probs.tolist()
        samples[k] = dict(
            entropy=entropy(x),
            purity=float(np.vdot(x, x).real),
            Q=float(np.vdot(Q, x).real),
            held_all_zero=float(np.vdot(held[0], x).real),
            records=obs,
        )
    return samples


def receipt():
    check()
    return dict(
        marks=READS,
        order="Lexicographic 0/4 strings, then even product probability on another copy",
        results=[ranks(j) for j in SITES],
        arms=experiments(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
