"""Entropy of one continuously observed triplet, with no renewal of its stocks."""

import argparse
import json
from math import log, log1p, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source import (
    measure as m,
)

HERE = Path(__file__).resolve().parent
RESULT = HERE / "readings.json"
IDENTITY = np.eye(3)
S, T = IDENTITY[[1, 0, 2]], IDENTITY[[0, 2, 1]]
Z = (1 + 1j * sqrt(8)) / 3
U = (IDENTITY + (Z - 1) * (IDENTITY - S) / 2) @ (
    IDENTITY + (Z.conjugate() - 1) * (IDENTITY - T) / 2
)
SITES = (0, 1, 8)
k = m.band.k


def binary(p):
    if p == 0 or p == 1:
        return 0.0
    return -p * log(p) - (1 - p) * log1p(-p)


def triplets():
    """Compute the lower's three-place density after removing the tree writes."""
    words, _ = m.price.component()
    h, _, _, _, labels = m.local()
    uniform = np.eye(3)[labels] / sqrt(30)
    states = uniform @ np.linalg.eigh(uniform.T @ h @ uniform)[1]
    idx = {word: i for i, word in enumerate(words)}
    sites, edges, _ = k.inventory()
    assert (0, 1) in edges and (1, 8) in edges
    assert sites[1] == (1, 1)
    out = np.zeros((3, 3, 3))
    for i, w in enumerate(words):
        lower = [j for j in SITES if w[j] == k.r.LOWER]
        assert len(lower) == 1 and lower[0] != 8
        colours = [j for j in SITES if j not in lower]
        # Uniform sums are invariant under swapping these two labels, even
        # when the two sites are not adjacent. This is an amplitude check.
        a, b = colours
        v = list(w)
        v[a], v[b] = v[b], v[a]
        m.band.close(states[i], states[idx[tuple(v)]])
        assert m.price.charges(v) == m.price.charges(w)
        j = lower[0]
        out[:, j, j] += states[i] ** 2
        swap = k.swap_term(w[0], w[1])
        assert abs(swap.flux) == 4
        dest = (swap.left, swap.right) + w[2:]
        if dest in idx:
            out[:, j, 1 - j] += m.F * states[i] * states[idx[dest]]
    p = (1 + 1 / m.S) / 2
    f = (m.S - 1) / (m.S + 1)
    m.band.close(states[:, 2] ** 2, f * states[:, 0] ** 2 + (1 - f) * states[:, 1] ** 2)
    m.band.close(
        (states[:, 2] @ h @ states[:, 2])
        - f * (states[:, 0] @ h @ states[:, 0])
        - (1 - f) * (states[:, 1] @ h @ states[:, 1]),
        m.S - 1,
    )
    return dict(
        low=out[0],
        same_address=f * out[0] + (1 - f) * out[1],
        middle=out[1],
        high=out[2],
        matched=(1 - p) * out[0] + p * out[2],
        half=(out[0] + out[2]) / 2,
        inside=(3 * out[0] + 2 * out[1] + out[2]) / 6,
    )


def readout(rho, signs):
    return [
        ((IDENTITY + q * signs) / 2) @ rho @ ((IDENTITY + q * signs) / 2)
        for q in (1, -1)
    ]


def probabilities(rho, n, reveal):
    """Explicit unselected word probabilities, ordered even before odd."""
    bank = readout(rho, S)
    if reveal:
        bank = [z for x in bank for z in readout(U @ x @ U.conj().T, T)]
    for i in range(n):
        swap = S if (i % 2 == 0) == reveal else T
        bank = [z for x in bank for z in readout(x, swap)]
    raw = np.asarray([np.trace(z).real for z in bank])
    if raw.min() < -1e-13:
        raise ValueError("Negative word mass")
    return np.maximum(raw, 0.0)


def horizon(R):
    """One neutral vacancy on a fresh regular rail, with two alternating matchings."""
    rail = [(1 + 3 * (i // 2) + i % 2, 1 + i % 2) for i in range(2 * R + 1)]
    assert all(b in k.neighbours(a) for a, b in zip(rail[:-1], rail[1:], strict=True))
    m.band.close((np.array(rail[-1]) - rail[0]) @ m.mesh.B / 3, [R, 0])
    w = [0] + [k.UPPER] * (len(rail) - 1)
    seen = set()
    layers = 0
    while True:
        tag = (w.index(0), layers % 2)
        if tag in seen:
            raise ValueError("No return")
        seen.add(tag)
        for i in range(layers % 2, len(rail) - 1, 2):
            swap = k.swap_term(w[i], w[i + 1])
            assert swap.flux == 0
            w[i], w[i + 1] = swap.left, swap.right
        layers += 1
        if w[0] == 0:
            return layers


def history(D, n):
    p = (1 + D) / 2
    e = 1 - p
    u = 2 * e / 3
    w = 1 - u
    tail = 4.0 ** (-n)
    hidden = (2 + tail) / 3 * binary(tail / (2 + tail))
    rate = w * binary(0.25)
    flag = binary(p) + e * binary(1 / 3)
    return dict(
        rate=rate,
        prefix=flag,
        conditional=n * rate,
        ordinary=binary(p) + e * (binary(1 / 3) - hidden) + n * rate,
        hidden=e * hidden,
    )


def data():
    rows = {}
    refs = triplets()
    sizes = {"0": 1, **{str(r): horizon(r) for r in (1, 2, 3, 42, 48, 55)}}
    for name, rho in refs.items():
        D = float(-np.trace(S @ rho))
        prefix = [z for x in readout(rho, S) for z in readout(U @ x @ U.conj().T, T)]
        disturbed = float(sum(z[2, 2].real for z in prefix))
        short = []
        for n in range(9):
            obs = history(D, n)
            for reveal, target in [
                (True, obs["prefix"] + obs["conditional"]),
                (False, obs["ordinary"]),
            ]:
                p = probabilities(rho, n, reveal)
                m.band.close(p.sum(), 1)
                m.band.close(-p[p > 0] @ np.log(p[p > 0]), target)
            short.append(obs["ordinary"])
        rows[name] = dict(
            D=D,
            triplet=rho.tolist(),
            prefix=probabilities(rho, 0, True).tolist(),
            after_at_8=disturbed,
            ordinary=short,
            windows={r: history(D, t - 1) for r, t in sizes.items()},
        )
    p0 = (1 + rows["inside"]["D"]) / 2
    beta = 0.5 * log((1 - p0) / p0) - 0.5 * binary(1 / 3)
    Rcoef = 4 * binary(0.25) / 3
    m.band.close(rows["high"]["D"] - rows["same_address"]["D"], m.S - 1)
    slopes = {}
    for lhs, rhs in [
        ("high", "same_address"),
        ("high", "low"),
        ("matched", "middle"),
        ("half", "middle"),
    ]:
        delta = rows[lhs]["D"] - rows[rhs]["D"]
        slopes[lhs + "_minus_" + rhs] = dict(
            D=delta,
            shell=m.LENGTH * delta,
            windows={
                r: dict(
                    conditional=(n - 1) * Rcoef * delta / 4,
                    full=(beta + (n - 1) * Rcoef / 4) * delta,
                )
                for r, n in sizes.items()
            },
        )
    return dict(layers=sizes, slope_per_pitch=Rcoef, readings=rows, slopes=slopes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    data_out = data()
    if parser.parse_args().verify:
        m.ruler.check(data_out, json.loads(RESULT.read_text()))
        print("Verified the prefix and ordinary histories, return horizons and slopes.")
    else:
        print(json.dumps(data_out, indent=2, allow_nan=False))
