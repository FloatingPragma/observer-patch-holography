"""Measure every live exchange angle with equal-charge colours at one stop."""

import json
from pathlib import Path

import numpy as np

from . import exterior_balance as e, joint_regions as jr

OUT = Path(__file__).with_suffix(".json")
# Ordered active pair, then the one waiting neighbour or the other active pair.
SITES = ((1, 0, 2, 3), (1, 2, 0), (2, 3, 0, 1), (4, 3, 5), (4, 5, 3, 2))
UNIT = e.UNIT


def inputs(sites, arms):
    n = len(sites)
    dim = 3**n
    r = np.zeros((dim, dim), complex)
    for psi, weight in arms:
        y = np.moveaxis(psi.reshape((3,) * 6), sites, range(n)).reshape(dim, -1)
        r += weight * (y @ y.conj().T)
    mix = e.ref.certificate()[-1] * np.eye(dim, dtype=complex) / dim
    for u, w in e.frames():
        a = jr.power(u, n)
        mix += w * (a @ r @ a.conj().T)
    yield "reference", mix
    # A pointer outside the retained slots has the same colour in bra and ket.
    words = np.indices((3,) * n).reshape(n, dim)
    tags = [words[sites.index(j)] if j in sites else np.zeros(dim, int) for j in (1, 3)]
    for s, label in [(1, "sum"), (-1, "difference")]:
        flag = (tags[0] + s * tags[1]) % 3
        yield label, mix * (flag[:, None] == flag)


def turns(eye, S, t):
    return np.cos(t) * eye + 1j * np.sin(t) * S


def outcomes(z, swaps, eye):
    s = swaps[0, 1]
    rows = []
    for j in range(2, 3 if len(eye) == 27 else 4):
        pair = swaps[0, j]
        signed = (np.trace(z @ pair).real, np.trace(z @ swaps[1, j]).real)
        matches = (1 + np.array(signed)) / 4
        cycle = np.trace(z @ s @ pair)
        frequencies = (
            1 + 2 * np.real(cycle * np.exp(-2j * np.pi * np.arange(3) / 3))
        ) / 3
        rows.append(np.r_[matches, frequencies])
    return np.array(rows)


def signal(rows):
    phase = np.exp(2j * np.pi * np.arange(3) / 3)
    return sum((b - a) - 0.5j * (f @ phase).imag for a, b, *f in rows)


def report():
    weights = e.ref.certificate()
    modes = list(e.eigenvectors())
    launch_a = []
    for psi in modes:
        r = psi.reshape(3, 81, 3)
        launch_a.append(np.einsum("ij,ajk->aik", e.A.conj().T, r).ravel())
    records = []
    for j, sites in enumerate(SITES):
        arms = list(zip(launch_a if j % 2 else modes, weights[:-1], strict=True))
        eye = np.eye(3 ** len(sites))
        swaps = {k: eye[v] for k, v in jr.swaps(len(sites)).items()}
        table = {}
        for name, rho in inputs(sites, arms):
            trial = [outcomes(rho, swaps, eye)]
            for a, b in [(1, 1), (0.5, 1), (1, 1.5)]:
                u = turns(eye, swaps[0, 1], np.pi * a / 4)
                if len(sites) == 4:
                    u = turns(eye, swaps[2, 3], np.pi * b / 4) @ u
                trial.append(outcomes(u @ rho @ u.conj().T, swaps, eye))
            table[name] = e.pack(trial)
        records.append(dict(sites=list(sites), tests=table))
    return dict(
        chart=json.loads(e.OUT.read_bytes())["chart"],
        scale=UNIT,
        columns=["match_0", "match_1", "cycle_0", "cycle_1", "cycle_2"],
        stops=["before", "native", "half_target", "other_changed"],
        records=records,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
