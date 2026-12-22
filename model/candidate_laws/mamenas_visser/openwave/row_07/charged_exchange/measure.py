"""Three marked qutrits, two holes, their public contacts and independent endpoint readers."""

import argparse
from functools import cache
from itertools import permutations, product
from pathlib import Path
import gzip
import hashlib
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.sphere_coincidence import (
    measure as sphere,
)
from .headline import decode

HERE = Path(__file__).resolve().parent
SEEDS = (911821, 911827)
N = 2**32
IDENTITY = np.eye(3)
EDGES = set(law.LABELLING)
WORDS = (0, 64, 256)
SIGNS = tuple(product((1, -1), repeat=3))
ARMS = ("free", "accompanied", "dephased", "orthogonal_blank", "changed_empty_sign")
BOOKING = ((0, 1), (1, 2)) * 8
SELECTORS = ["exchange", *("basis" + str(k) for k in range(4))]


def encoded(d):
    return (
        json.dumps(d, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()


def store(name, raw, writing):
    path = HERE / name
    if writing:
        path.write_bytes(gzip.compress(raw, mtime=0) if name.endswith(".gz") else raw)
    else:
        old = (
            gzip.decompress(path.read_bytes())
            if name.endswith(".gz")
            else path.read_bytes()
        )
        if raw != old:
            raise ValueError("source replay changed " + name)


def face(a):
    def seam(i, j):
        return tuple(sorted((i, j))) in EDGES

    for b, c, d, e in permutations([p for p in range(12) if p != a], 4):
        if b < c and all(
            seam(i, j) for i, j in ((a, b), (b, c), (c, a), (b, d), (c, e), (d, e))
        ):
            return a, b, c, d, e
    raise ValueError("no matching laboratory face")


def triple(a, b, c):
    return np.kron(a, np.kron(b, c))


def swap(i, j):
    coordinates = np.arange(27).reshape(3, 3, 3)
    return np.eye(27)[coordinates.swapaxes(i, j).ravel()]


def filled():
    epsilon = np.zeros((3, 3, 3))
    for p in permutations(range(3)):
        parity = sum(p[i] > p[j] for i, j in ((0, 1), (0, 2), (1, 2)))
        epsilon[p] = (-1) ** parity / math.sqrt(6)
    return epsilon.ravel()


DET = filled()
F = {ij: swap(*ij) for ij in ((0, 1), (1, 2), (0, 2))}
T = np.eye(27)


def plus(rho, port):
    data = rho.reshape((3,) * 6)
    other = [a for a in range(3) if a != port]
    perm = [port, *other, 3 + port, *(3 + a for a in other)]
    m = data.transpose(perm).reshape(3, 9, 3, 9).trace(axis1=1, axis2=3)
    return float((1 + np.trace(m @ m).real) / 2)


def choose(rng, total, values):
    weights = np.array(values, dtype=float).ravel()
    if weights.min() < -1e-10 or abs(weights.sum() - 1) > 1e-8:
        raise ValueError("incomplete detector")
    weights = np.maximum(weights, 0.0)
    return rng.multinomial(int(total), weights / weights.sum()).tolist()


def preparation(rays):
    v = triple(*rays)
    steps = []
    for i, j in BOOKING:
        rho = np.outer(v, v)
        projected = (v - F[(i, j)] @ v) / 2
        weight = float(projected @ projected)
        first, second = plus(rho, i), plus(rho, j)
        # AA, BB, crossed sign (+,−). The frame correction exactly cancels the booked turn.
        probabilities = triple(
            [first, 1 - first], [second, 1 - second], [1 - weight, weight]
        )
        steps.append(probabilities.tolist())
        if weight < 1e-28:
            return steps, None
        v = projected / math.sqrt(weight)
    return steps, np.outer(v, v)


def arrivals(steps, rng):
    n = N
    events = []
    for weights in steps:
        bank = choose(rng, n, weights)
        n = sum(bank[1::2])
        events.append(bank)
    return events, n


@cache
def turn(a, b):
    edge = tuple(sorted((a, b)))
    full = sum(law.seam_kraus(edge, math.sqrt(2)))
    if np.max(abs(full[3:, 3:].imag)) > 1e-11:
        raise ValueError("the registered occupied turn was not real")
    return full[3:, 3:].real


def release(rho, stations, arm):
    if arm == "dephased":
        rho = np.diag(np.diag(rho))
    x, y = (plus(rho, j) for j in range(2))
    branches = []
    for aa, bb, ab in SIGNS:
        factor = (x if aa == 1 else 1 - x) * (y if bb == 1 else 1 - y)
        proj = (T + ab * F[(0, 1)]) / 2
        out = proj @ rho @ proj
        weight = float(np.trace(out))
        phi = max(0, min(2, aa + bb - 2 * ab))
        if phi not in (0, 2):
            raise ValueError("unregistered single-shot turn")
        rot = turn(*stations[:2]) if phi else IDENTITY
        if arm == "free":
            unitary = triple(rot, rot, IDENTITY)
        else:
            unitary = triple(rot, rot, rot)
        after = unitary @ out @ unitary.T
        branches.append(
            (max(0.0, weight * factor), after / weight if weight > 1e-18 else None)
        )
    return branches


def four_bases():
    q = np.arange(3)
    omega = np.exp(2j * np.pi / 3)
    return [IDENTITY] + [
        omega ** (k * q[:, None] ** 2 + q[:, None] * q[None, :]) / math.sqrt(3)
        for k in range(3)
    ]


BASIS = [triple(u, u, u) for u in four_bases()]


def outcomes(rho, arm):
    # Both retained transfer branches are +/moved. They exchange whole slots at zero booking.
    # On the output order A,D,E the marked ray is therefore identical to the released A,B,C ray.
    mat = float(np.trace(rho @ F[(1, 2)]).real)
    hole = (
        0.5
        if arm == "orthogonal_blank"
        else (0.0 if arm == "changed_empty_sign" else 1.0)
    )
    exchange = np.kron([hole, 1 - hole], [(1 + mat) / 2, (1 - mat) / 2])
    patterns = [np.diag(b.conj().T @ rho @ b).real for b in BASIS]
    return [exchange, *patterns]


def simulate(steps, branches, arm, rng):
    weights = [w for w, _ in branches]
    tables = [outcomes(o, arm) if o is not None else None for _, o in branches]
    block = {}
    for k, meter in enumerate(SELECTORS):
        prep, n = arrivals(steps, rng)
        release_counts = choose(rng, n, weights)
        cohort = []
        for j, nw in enumerate(release_counts):
            if not nw:
                cohort.append(None)
                continue
            post = branches[j][1]

            # For each move: an independent AA on the current donor, BB=+ for the pure blank.
            # A mixed crossing has equiprobable •sign × address•, for either self sign.
            def evacuate(total, site):
                p = plus(post, site)
                vals = np.repeat([p / 4, (1 - p) / 4], 4)
                return choose(rng, total, vals)

            first = evacuate(nw, 1)
            second = evacuate(first[0] + first[4], 2)
            hits = choose(rng, second[0] + second[4], tables[j][k])
            # The repeat B,C,D,E sharp sector measurement is an exact block eigenword.
            cohort.append([first, second, ["0011", sum(hits)], hits])
        block[meter] = [prep, release_counts, cohort]
    return block


def acquire():
    rngs = [np.random.default_rng(s) for s in SEEDS]
    form = json.loads(gzip.decompress((sphere.HERE / "formation.json.gz").read_bytes()))
    archive = json.loads(gzip.decompress((sphere.HERE / "counts.json.gz").read_bytes()))
    roots = {}
    for level, rows in form["levels"].items():
        for cell in rows["cells"]:
            code = sphere.clock.rest.sphere.first_word(cell)
            pts = (
                [code.index(1)]
                if sum(code) == 1
                else ([1, 2, 4, 10] if level == "13" and cell["cell"] == 0 else [])
            )
            for p in pts:
                tape = sphere.clock.rest.sphere.steps(cell)
                initial = sphere.clock.rest.material(tape, p, 1, math.sqrt(2))[0][
                    :, 0
                ].real
                mover = sphere.clock.rest.material(
                    tape, p, 1, archive["weak_contrast"]
                )[0].real
                rays = [np.linalg.matrix_power(mover, k) @ initial for k in WORDS]
                rays = [v / np.linalg.norm(v) for v in rays]
                roots[f"{level}/{cell['cell']}/{p}"] = (face(p), rays)
    result = {
        "starts": N,
        "seeds": SEEDS,
        "waits": WORDS,
        "arms": list(ARMS),
        "raw_convention": "See DESIGN.md and README.md for the contact and outcome indices.",
        "sources": {},
    }
    for name, (stations, rays) in [*roots.items(), ("control/filled", (face(0), None))]:
        if rays is None:
            steps, rho = [], np.outer(DET, DET)
            same = None
        else:
            steps, rho = preparation(rays)
            same_steps, same = preparation([rays[0]] * 3)
            if same is not None:
                raise ValueError("equal donor control passed")
            same = [arrivals(same_steps, rng)[0] for rng in rngs]
        native = {}
        polar = []
        for rng in rngs:
            bank = []
            for basis in BASIS:
                flags, n = arrivals(steps, rng)
                counts = (
                    choose(rng, n, np.diag(basis.conj().T @ rho @ basis).real)
                    if n
                    else [0] * 27
                )
                bank.append([flags, counts])
            polar.append(bank)
        for arm in ARMS:
            if rho is None:
                native[arm] = [
                    {
                        meter: [arrivals(steps, rng)[0], [0] * 8, [None] * 8]
                        for meter in SELECTORS
                    }
                    for rng in rngs
                ]
                continue
            branches = release(rho, stations, arm)
            native[arm] = [simulate(steps, branches, arm, rng) for rng in rngs]
        result["sources"][name] = {
            "addresses": stations,
            "rays": None if rays is None else [v.tolist() for v in rays],
            "active_turn": turn(*stations[:2]).tolist(),
            "equal_refusal": same,
            "prepared_orbitals": polar,
            "banks": native,
        }
    return result


def main():
    par = argparse.ArgumentParser(description=__doc__)
    par.add_argument("--write", action="store_true")
    writing = par.parse_args().write
    data = acquire()
    store("counts.json.gz", encoded(data), writing)
    summary = decode(data)
    store(
        "results.json",
        (
            json.dumps(summary, sort_keys=True, indent=2, allow_nan=False) + "\n"
        ).encode(),
        writing,
    )
    print(json.dumps(summary["summary"], sort_keys=True))
    print("Original ledger sha256", hashlib.sha256(encoded(data)).hexdigest())


if __name__ == "__main__":
    main()
