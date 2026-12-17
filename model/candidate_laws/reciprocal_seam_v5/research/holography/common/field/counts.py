"""Run the registered v5 sector and optionally the Collider multinomial backend."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

from .check import HERE, LEAF, C, N, compare, physical, trees
from .menu import menu

SEED = 2026121708
SHOTS = 2**36


def source_table(sites):
    def packet(v):
        return np.outer(v, v.conj()) / np.vdot(v, v)

    I = np.eye(N)
    rng = np.random.default_rng(1058)
    centre = I[sites.index(C)]
    other = I[sites.index(1119)]
    A = rng.normal(size=(N, 5)) + 1j * rng.normal(size=(N, 5))
    mixed = A @ A.conj().T
    return {
        "C": packet(centre),
        "plus": packet(centre + 1j * other),
        "flat": packet(np.ones(N)),
        "mixed": mixed / mixed.trace(),
        "uniform_mixture": I / N,
        "minus": packet(centre - 1j * other),
        "leaf": packet(I[sites.index(LEAF)]),
    }


def laws(held):
    panels = list(trees())
    sites = panels[0][0]
    sources = source_table(sites)
    s = np.stack(list(sources.values()))
    i, j = sites.index(C), sites.index(1119)
    gates = [physical(a)[0] for a in panels]
    # The terminal two-site check parks every spectator.
    local, _ = physical_pair()
    pair = np.eye(N, dtype=complex)
    pair[np.ix_([i, j], [i, j])] = local
    gates.append(pair)
    probabilities = []
    for g, n, b, t in menu(held):
        U = gates[g]
        rho = s
        if t >= 0:
            P = np.linalg.matrix_power(U, t)
            rho = P @ s @ P.conj().T
            k = j if t > 0 else i
            mask = np.arange(N) != k
            rho[:, k, mask] = 0
            rho[:, mask, k] = 0
        T = np.linalg.matrix_power(U, n - max(0, t))
        p = (T @ rho @ T.conj().T)[:, b, b]
        assert (
            np.max(abs(p.imag)) < 1e-11
            and p.real.min() > -1e-11
            and p.real.max() < 1 + 1e-11
        )
        probabilities.append(p.real.clip(0, 1))
    return list(sources), np.array(probabilities).T


def physical_pair():
    from ..... import dynamics

    pair = dynamics.Sector([(0, 1)], {0: 2, 1: 1}, [0])
    return np.column_stack([pair.evolve(1, initial=v) for v in np.eye(2)]), pair.layers


def local_copy(rng, trials, law):
    # Reproduce the released files from their two-category multinomial rule.
    order = np.argsort(law, kind="stable")
    ordered = np.round(np.asarray(law)[order], 13)
    return rng.multinomial(trials, ordered)[np.argsort(order)]


def draw(held, sampler=local_copy):
    tags, p = laws(held)
    rng = np.random.default_rng(SEED + int(held))
    counts = [
        [int(sampler(rng, SHOTS, np.array([z, 1 - z]))[0]) for z in row] for row in p
    ]
    data = {
        "manifest": compare.PIN,
        "seed": SEED + int(held),
        "shots": SHOTS,
        "design": compare.digest(HERE / "PLAN.md"),
        "counts": counts,
    }
    if held:
        data.update(
            keys=tags,
            training=compare.digest(HERE / "opening.json"),
            forecast=compare.digest(HERE / "forecast.json"),
        )
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("opening", "held"))
    parser.add_argument(
        "--collider", type=Path, help="Collider repository root to draw new counts"
    )
    args = parser.parse_args()
    held = args.stage == "held"
    path = HERE / (args.stage + ".json")
    if args.collider:
        sys.path.insert(0, str(args.collider / "science" / "paired_space"))
        from beacon_calibration import sample

        if held:
            assert json.loads((HERE / "forecast.json").read_text())[
                "training"
            ] == compare.digest(HERE / "opening.json")
        with path.open("x") as f:
            f.write(json.dumps(draw(held, sample), separators=(",", ":")) + "\n")
    else:
        assert draw(held) == json.loads(path.read_text())
        print(args.stage, "measurements replayed")


if __name__ == "__main__":
    main()
