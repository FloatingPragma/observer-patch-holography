"""Route charged ejecta and holes, recording their complete transfer and comparison outcomes."""

import argparse
import gzip
from itertools import product
import json
import math

import numpy as np

from . import measure as m
from .route_headline import read_records

F = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
SEEDS = (912013, 912017)
MODES = (
    "independent_zero",
    "separate_clocks",
    "same_filled",
    "separate_filled",
    "symmetric_matched",
)
ROUTES = ("forward", "reverse")
FRAMES = ("fixed", "transported")
TAGS = ("crossed", "home")
DIR = m.HERE


def reduced_pair(rho):
    t = rho.reshape(3, 3, 3, 3)
    return t.trace(axis1=1, axis2=3), t.trace(axis1=0, axis2=2)


def source_state(data, key):
    raw = data["sources"][key]
    rays = [np.asarray(v) for v in raw["rays"]]
    steps, filled = m.preparation(rays)
    a = math.prod(sum(p[1::2]) for p in steps)
    branches = m.release(filled, raw["addresses"], "accompanied")
    three = sum(w * right for w, right in branches if right is not None)
    pair = three.reshape(3, 9, 3, 9).trace(axis1=0, axis2=2)
    pair = (pair + F @ pair @ F) / 2
    md, me = reduced_pair(pair)
    np.testing.assert_allclose(md, me, atol=2e-12, rtol=0)
    vals, vecs = np.linalg.eigh(md)
    sym = sum(v * np.outer(np.kron(u, u), np.kron(u, u)) for v, u in zip(vals, vecs.T))
    initial = [np.outer(v, v) for v in rays]
    arms = {
        "independent_zero": (np.kron(initial[0], initial[0]), [1.0, 0.25, 0.25]),
        "separate_clocks": (np.kron(initial[0], initial[1]), [1.0, 0.25, 0.25]),
        "same_filled": (pair, [a, 0.25, 0.25]),
        "separate_filled": (np.kron(md, me), [a, 0.25, 0.25] * 2),
        "symmetric_matched": (sym, [a, 0.25, 0.25]),
    }
    for mode in ("separate_filled", "symmetric_matched"):
        for one in reduced_pair(arms[mode][0]):
            np.testing.assert_allclose(one, md, atol=3e-12, rtol=0)
    ma = three.reshape(3, 9, 3, 9).trace(axis1=1, axis2=3)
    return raw["addresses"], rays, arms, ma


def throughput(steps, n, rng):
    numbers = []
    for gate in steps:
        n = int(rng.binomial(n, gate))
        numbers.append(n)
    return numbers


def rotations(path, direction, signs, block):
    left, right, v = path
    if direction == "reverse":
        left, right = right, left
    edges = ((left, v), (right, left), (v, right))
    mat = []
    for (a, b), sg in zip(edges, signs):
        full = sum(m.law.seam_kraus(tuple(sorted((a, b))), math.sqrt(2) if sg else 0))
        section = slice(3 * block, 3 * block + 3)
        mat.append(full[section, section].real)
    first, second = mat[2] @ mat[0], mat[1]
    return (second, first) if direction == "reverse" else (first, second)


def route_trials(n, variable, rng):
    # Disposition ordered variable self sign, crossed sign (+/−), moved/stayed.
    # The other (blank on the ejected routes) self sign is positive with certainty.
    ledger = {}
    current = {"": n}
    for slot in range(3):
        upcoming = {}
        p = variable[slot]
        weighted = np.repeat([p / 4, (1 - p) / 4], 4)
        for prefix, count in current.items():
            vals = m.choose(rng, count, weighted)
            ledger[prefix] = vals
            upcoming[prefix + "0"] = vals[0] + vals[4]
            upcoming[prefix + "1"] = vals[2] + vals[6]
        current = upcoming
    return ledger, current


def native_route(rho, steps, path, direction, rng, n, arms, block=1, buffer=None):
    one, two = reduced_pair(rho)

    def self_plus(x):
        return (1 + float(np.trace(x @ x))) / 2

    p, q = (
        (self_plus(one), self_plus(two))
        if direction == "forward"
        else (self_plus(two), self_plus(one))
    )
    variable = [p, q, p] if block == 1 else [self_plus(buffer)] * 3
    moments = {}
    for signs in product((0, 1), repeat=3):
        x, y = rotations(path, direction, signs, block)
        turn = np.kron(x, y)
        fixed = float(np.trace(turn @ rho @ turn.T @ F))
        transported = float(np.trace(rho @ F))
        moments["".join(str(z) for z in signs)] = (fixed, transported)
    bank = {}
    for mode in arms:
        source = throughput(steps, n, rng)
        records, arrived = route_trials(source[-1], variable, rng)
        final = {}
        for word, cnt in arrived.items():
            f = moments[word][FRAMES.index(mode)]
            final[word] = m.choose(rng, cnt, [(1 + f) / 2, (1 - f) / 2])
        bank[mode] = [source, records, final]
    return bank


def tagged_route(steps, rng, n):
    # These are dedicated calibrations with a pure opposite-sector buffer and two labelled Bell halves.
    bank = {}
    for meter in TAGS:
        source = throughput(steps, n, rng)
        records, arrived = route_trials(source[-1], [2 / 3] * 3, rng)
        prob = 1.0 if meter == "crossed" else 1 / 9
        bank[meter] = [
            source,
            records,
            {w: m.choose(rng, cnt, [prob, 1 - prob]) for w, cnt in arrived.items()},
        ]
    return bank


def ramsey(steps, rng, n):
    banks = {}
    for pointer, phase, quad in product(
        ("which", "matched_control"), (0, 1), ("X", "Y")
    ):
        source = throughput(steps, n, rng)
        tested = int(rng.binomial(source[-1], 1 / 8))
        # Coherent balanced path preparation is supplied. A registered first-hop record is orthogonal
        # to the parked record; the phase-sensitive positive control supplies the same pointer word.
        c = (1 - 2 * phase) if pointer == "matched_control" and quad == "X" else 0
        banks[f"{pointer}/{phase}/{quad}"] = [
            source,
            tested,
            m.choose(rng, tested, [(1 + c) / 2, (1 - c) / 2]),
        ]
    return banks


def acquire():
    data = json.loads(gzip.decompress((DIR / "counts.json.gz").read_bytes()))
    rngs = [np.random.default_rng(k) for k in SEEDS]
    result = {"station_seeds": SEEDS, "sources": {}}
    for key in sorted(k for k in data["sources"] if k != "control/filled"):
        ad, rays, arms, ma = source_state(data, key)
        a, b, c, d, e = ad
        z = min(
            i
            for i in range(12)
            if i not in ad
            and tuple(sorted((d, i))) in m.EDGES
            and tuple(sorted((e, i))) in m.EDGES
        )
        entries = {}
        for mode, (rho, steps) in arms.items():
            n = 2**48 if mode == "separate_filled" else 2**34
            panels = []
            for rng in rngs:
                meters = {}
                for direction in ROUTES:
                    meters[direction] = native_route(
                        rho, steps, (d, e, z), direction, rng, n, FRAMES
                    )
                clocks = {}
                for i, v in enumerate(rays[:2]):
                    t = np.outer(v, v)
                    for j, right in enumerate(reduced_pair(rho)):
                        source = throughput(steps, n, rng)
                        p = float(np.trace(t @ right))
                        clocks[f"{j}/{i}"] = [
                            source,
                            m.choose(rng, source[-1], [p, 1 - p]),
                        ]
                panels.append({"motion": meters, "clocks": clocks})
            entries[mode] = {"start": n, "gates": steps, "panels": panels}
        # Physical holes and tagged-transfer controls use the same filled host and removal gates.
        aux = []
        blank = np.array([1.0, 0.0, 0.0])
        hole = np.outer(np.kron(blank, blank), np.kron(blank, blank))
        steps = arms["same_filled"][1]
        for rng in rngs:
            n = 2**34
            aux.append(
                {
                    "holes": {
                        direction: native_route(
                            hole, steps, (b, c, a), direction, rng, n, FRAMES, 0, ma
                        )
                        for direction in ROUTES
                    },
                    "tagged": {
                        f"{obj}/{d}": tagged_route(steps, rng, n)
                        for obj, d in product(("holes", "charges"), ROUTES)
                    },
                    "ramsey": ramsey(steps, rng, n),
                }
            )
        result["sources"][key] = {
            "addresses": [*ad, z],
            "tests": entries,
            "auxiliary": aux,
        }
    return result


def main():
    from hashlib import sha256

    par = argparse.ArgumentParser(description=__doc__)
    par.add_argument("--write", action="store_true")
    write = par.parse_args().write
    result = acquire()
    raw = m.encoded(result)
    m.store("route_counts.json.gz", raw, write)
    decoded = read_records(result)
    m.store(
        "route_results.json",
        (json.dumps(decoded, indent=2, sort_keys=True) + "\n").encode(),
        write,
    )
    print(decoded["summary"])
    print("Original route ledger sha256", sha256(raw).hexdigest())


if __name__ == "__main__":
    main()
