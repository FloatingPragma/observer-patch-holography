"""Check the two-copy encoding at each command and at the terminal detectors."""

import argparse
import hashlib
import json
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
from subprocess import check_output

import numpy as np
from scipy.linalg import expm

from .measure import HERE, N, require, source


RING = range(N)
WORDS = list(permutations(RING, 2))
COPIES = list(product(RING, repeat=2))
ENCODE = [COPIES.index(w) for w in WORDS]


def matrix(columns, basis):
    """From recorded permutations to ordered basis columns."""
    images = [basis.index(columns[w]) for w in basis]
    require(sorted(images) == list(range(len(basis))), "not a permutation")
    return np.eye(len(basis), dtype=int)[:, images]


def command(joint, red, green):
    copies = np.kron(red, green)
    require(
        np.array_equal(copies[:, ENCODE], np.eye(N * N, dtype=int)[:, ENCODE] @ joint),
        "command mismatch",
    )
    return copies


def columns(rows):
    def extract(name, bond, action):
        return {tuple(r[0]): tuple(r[action]) for r in rows[name] if r[1] == bond}

    commands = []
    for j in RING:
        for op in (2, 3):
            r, g = [
                matrix(extract(name, j, op), [(k,) for k in RING])
                for name in ("red", "green")
            ]
            z = matrix(extract("both", j, op), WORDS)
            pair = command(z, r, g)
            if op == 3:
                commands.append(pair)
    return commands


def routed(commands):
    for a, b in combinations(RING, 2):
        path = list(range(a, b)) + list(range(b - 2, a - 1, -1))
        for start in ((a, b), (b, a)):
            v = COPIES.index(start)
            for j in path:
                v = int(np.argmax(commands[j][:, v]))
            require(COPIES[v] == start[::-1], "parity route")


def selector(commands, baseline):
    reference = json.loads((HERE / "parity.json").read_text())["infinite_selector"]
    for sharp, record in zip(baseline["scales"], reference, strict=True):
        mu = F(record["mu"])
        require(mu == F(sharp["mu"]), "different settings")
        # Each copied launch has amplitude 1/sqrt(10). Strip that factor here.
        amp = [F(0)] + list(map(F, sharp["terminal_from_one"]))
        wave = np.array([amp[(j - i) % N] for i, j in COPIES], dtype=object)
        for k, (i, j) in enumerate(COPIES):
            moved = sum((wave[cmd[:, k].argmax()] for cmd in commands), F(0))
            require(
                (mu + F(N, 2)) * wave[k] - moved / 2 == mu * int((j - i) % N == 1),
                "two-copy stopped equation",
            )
        bins = [[F(0), F(0)] for _ in range(N // 2)]
        for i, j in combinations(RING, 2):
            d = min(j - i, N - j + i)
            a, b = wave[COPIES.index((i, j))], wave[COPIES.index((j, i))]
            for k, sign in enumerate([1, -1]):
                bins[d - 1][k] += (a + sign * b) ** 2 / (2 * N)
        require(
            [[str(x) for x in row] for row in bins] == record["bins"], "parity mismatch"
        )
        require(
            1 - sum(x * x for x in wave) / N == F(record["failure"]), "selector failure"
        )


def sign_effects():
    # Double each sign effect to keep Gaussian integer entries.
    result = []
    for scale in (1, 2):
        states = []
        for i, j in WORDS:

            def local(k):
                red, green = int(i == k), int(j == k)
                return red + 2 * green if scale == 1 else 2 * red + green

            states.append((local(0), local(1), tuple(local(k) for k in range(2, N))))
        keys = np.array([x[:2] for x in states])
        same = np.array([[a[2] == b[2] for b in states] for a in states])
        red, green = (1, 2) if scale == 1 else (2, 1)

        def projector(axis, sign):
            m = np.zeros((4, 4), dtype=complex)
            if sign:
                m[red, red] = m[green, green] = 1
                m[green, red] = sign * axis
                m[red, green] = sign * np.conjugate(axis)
            else:
                m[0, 0] = 2
            return m

        settings = []
        for x, y in product((1, -1, 0), repeat=2):
            first = projector(1, x)[keys[:, 0, None], keys[:, 0]]
            second = projector(1j, y)[keys[:, 1, None], keys[:, 1]]
            settings.append(same * first * second)
        require(
            np.array_equal(sum(settings), 4 * np.eye(len(WORDS))),
            "missing sign outcome",
        )
        result.append(np.array(settings))
    require(np.array_equal(*result), "terminal effect mismatch")
    return result[1] / 4


def exposure(commands):
    effects = sign_effects()
    h = (N * np.eye(N * N) - sum(commands)) / 2
    reference = json.loads((HERE / "orders.json").read_text())["coherent"]
    for row in reference:
        t = float(F(row["exposure"]))
        wave = expm(-1j * t * h)[ENCODE, COPIES.index((0, 1))]
        for variant in ("ordered", "dephased"):
            density = np.outer(wave, wave.conj())
            if variant == "dephased":
                density = np.diag(density.diagonal())
            expected = np.array(row[variant])
            raw = np.einsum("ijk,kj->i", effects, density).reshape(3, 3)
            require(np.max(abs(expected - raw)) < 2e-12, "sign law")


def verify(ldc):
    data = json.loads((HERE / "readings.json").read_text())
    raw = check_output(
        ["node", HERE / "contacts.mjs", ldc], input=json.dumps(source()).encode()
    )
    require(
        hashlib.sha256(raw).hexdigest() == data["raw_sha256"], "changed kernel output"
    )
    commands = columns(json.loads(raw))
    routed(commands)
    selector(commands, data)
    exposure(commands)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ldc", type=Path, default=HERE.parents[6] / "large-defect-collider"
    )
    args = parser.parse_args()
    verify(args.ldc)
    print(
        "Matched 1,800 command columns, 45 routing pairs, 7 parity laws, 9 local effects and 3 exposures."
    )
