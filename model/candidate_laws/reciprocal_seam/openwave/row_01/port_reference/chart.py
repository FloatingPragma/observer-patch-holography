"""Weak turn and occupied-address readout. No electric response is an input."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from typing import NamedTuple

import numpy as np

from model.executable_model.carrier import (
    CELL_SEAMS,
    icosahedron_from_coordinates,
    isomorphism,
)

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
MANIFEST = LAW / "runs/manifest.json"
SPHERE = LAW / "runs/level1-seed2026120113.npz"
CERT = LAW / "coupled/gauge/atomic-rechart.json"
WORDS = "port_maps_and_native_word_witnesses"
TARGET = (3, 8, 3)
TOL = 2e-12


def require(condition, message):
    if not condition:
        raise ValueError(message)


def receipt(path, expected):
    key = sha256(path.read_bytes()).hexdigest()
    require(key == expected, path.name)
    return key


class Ztau(NamedTuple):
    """a + b τ, where τ² = 1 − τ and τ is positive."""

    a: int
    b: int

    def __neg__(self):
        return Ztau(-self.a, -self.b)

    def __add__(self, other):
        return Ztau(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        a, b = self
        c, d = other
        return Ztau(a * c + b * d, a * d + b * c - b * d)

    def half(self):
        require(self.a % 2 == self.b % 2 == 0, "outside the binary lift lattice")
        return Ztau(self.a // 2, self.b // 2)

    def value(self):
        return self.a + self.b * (5**0.5 - 1) / 2


ZERO, TAU, TWO = Ztau(0, 0), Ztau(0, 1), Ztau(2, 0)
IDENTITY = (TWO, ZERO, ZERO, ZERO)
Z_TURN = (ZERO, ZERO, ZERO, TWO)


def compose(left, right):
    """Twice a quaternion in the a I − i v·σ convention."""
    a, x, y, z = left
    b, u, v, w = right
    return tuple(
        t.half()
        for t in (
            a * b - x * u - y * v - z * w,
            a * u + b * x + y * w - z * v,
            a * v + b * y + z * u - x * w,
            a * w + b * z + x * v - y * u,
        )
    )


def inverse(q):
    a, x, y, z = q
    return a, -x, -y, -z


def rotate(turns, word):
    q = IDENTITY
    for p in word:
        q = compose(turns[p], q)
    return q


def frames():
    """Same coordinate ordering and first graph isomorphism as current_epoch."""
    points, edges = icosahedron_from_coordinates()
    order = isomorphism(CELL_SEAMS, edges)
    # The exact Galois conjugate of φ is −τ. Multiply the conjugate
    # coordinates by φ to get the numerator of the vertex quaternion.
    phi = (1 + 5**0.5) / 2
    lookup = {
        0: ZERO,
        1: Ztau(1, 1),
        -1: Ztau(-1, -1),
        phi: Ztau(-1, 0),
        -phi: Ztau(1, 0),
    }
    return [(TAU, *(lookup[x] for x in points[p])) for p in order]


def shortest(turns):
    census = []
    for n in range(4):
        counts = Counter()
        hits = []
        for word in product(range(12), repeat=n):
            q = rotate(turns, word)
            counts[q] += 1
            if q in (Z_TURN, inverse(Z_TURN)):
                hits.append([word, 1 if q == Z_TURN else -1])
        census.append(
            dict(
                length=n,
                words=sum(counts.values()),
                distinct=len(counts),
                signed_hits=hits,
            )
        )
    return census


def matrix(q):
    a, x, y, z = [t.value() / 2 for t in q]
    return np.array([[a - 1j * z, -y - 1j * x], [y - 1j * x, a + 1j * z]])


def pulse(projector, theta):
    return np.eye(2) + np.expm1(-1j * theta) * projector


def port_checks(turns, cert):
    """Exact antipodes and a numerical check of both signs in the compiler."""
    axes = np.array([[v.value() for v in q[1:]] for q in turns])
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    projectors = (np.eye(2) + np.einsum("ij,jkl->ikl", axes, pauli)) / 2
    pairs = cert["two_pulse_vertex_generators"]
    require([p for p, _ in pairs] == list(range(12)), "port ordering")
    for p, opposite in pairs:
        require(turns[opposite] == inverse(turns[p]), "antipode")
        require(compose(turns[p], turns[opposite]) == IDENTITY, "vertex norm")

        def duo(a, b):
            return pulse(projectors[opposite], b) @ pulse(projectors[p], a)

        require(
            np.max(abs(duo(2 * np.pi / 5, -2 * np.pi / 5) - matrix(turns[p]))) < TOL,
            "fifth turns",
        )
        for sign in (-1, 1):
            step = sign * np.pi / 6
            r = np.linalg.matrix_power(duo(step, step), 3)
            require(
                np.max(abs(r + 1j * sign * np.eye(2))) < TOL, "antipodal quarter turn"
            )
            require(abs(np.linalg.det(r) + 1) < TOL, "double")
    return pairs, projectors


def classify(turns, rows):
    """Store exact z numerators. They suffice for both signs and all twelve ports."""
    lifts, menu = [], []
    for row in rows:
        permutation = row["map"]
        words = row["vertex_generator_words"]
        q, r = [rotate(turns, word) for word in words]
        require(q == tuple(-x for x in r), "opposite lifts")
        for x in (q, r):
            require(compose(x, inverse(x)) == IDENTITY, "chart norm")
            require(
                all(
                    compose(compose(x, t), inverse(x)) == turns[permutation[p]]
                    for p, t in enumerate(turns)
                ),
                "weak covariance",
            )
            lifts.append(x)
        selected = min(words, key=lambda w: (len(w), w))
        y = rotate(turns, selected)
        menu.extend([y, inverse(y)])
    require(len(set(lifts)) == len(lifts) == 120, "signed cover")
    require(len(set(tuple(row["map"]) for row in rows)) == 60, "proper maps")

    def summary(entries):
        bins = Counter(q[3] for q in entries)
        return dict(
            distinct=len(set(entries)),
            z_numerators=[q[3] for q in entries],
            counts=[[v, n] for v, n in sorted(bins.items())],
            positive_Z=[i for i, q in enumerate(entries) if q == Z_TURN],
            negative_Z=[i for i, q in enumerate(entries) if q == inverse(Z_TURN)],
        )

    return dict(lifts=summary(lifts), compiler=summary(menu))


def home_probability(real_part):
    """Order sign is + for occupied at 17 and − for occupied at 14."""
    return (1 + real_part) / 2


def apparatus(word, tag, marked=False):
    """Two order sectors, each carrying a stock from U,L,D. The tag is
    any diagonal unitary on these branches, as for a translation character.
    Give a retained order record orthogonal states by summing probabilities.
    """
    identity = np.eye(3)
    Z = np.zeros((3, 3), complex)
    T = np.diag(tag)
    S = np.block([[Z, T.conj().T], [T, Z]])
    splitter = (np.eye(6) + 1j * S) / np.sqrt(2)
    expose = np.block([[identity, Z], [Z, word]])
    require(np.max(abs(S @ S - np.eye(6))) < TOL, "invalid translation phase")
    outputs = expose @ splitter[:, :3]
    undo = splitter.conj().T
    if marked:
        p = sum(abs(undo[:3, k : k + 3] @ outputs[k : k + 3]) ** 2 for k in (0, 3))
    else:
        p = abs(undo[:3] @ outputs) ** 2
    return p.sum(axis=0)


def controls(turns, rows):
    # Adjacent split order branches may carry arbitrary phase tags. These
    # probes check the derivation, they never set a stock's electric value.
    tags = [np.ones(3), [1j, 1j, -1], np.exp(1j * np.array([0.73, -0.55, 2.23]))]

    def check(w, expected, marked=False):
        for tag in tags:
            p = apparatus(w, tag, marked)
            require(max(abs(p - np.array(expected))) < TOL, "occupied address")

    for row in rows:
        for word in row["vertex_generator_words"]:
            q = rotate(turns, word)
            for sign in (-1, 1):
                operator = -np.eye(3, dtype=complex)
                operator[:2, :2] = -1j * sign * matrix(q)
                p = home_probability(-sign * q[3].value() / 2)
                check(operator, [p, 1 - p, 0])
    selected = rotate(turns, TARGET)
    expected = {}
    for name, chart, sign, marked, target in (
        ("selected", selected, -1, False, [1, 0, 0]),
        ("opposite_lift", inverse(selected), -1, False, [0, 1, 0]),
        ("positive_pulses", selected, 1, False, [0, 1, 0]),
        ("no_chart", IDENTITY, -1, False, [0.5, 0.5, 0]),
        ("retained_path", selected, -1, True, [0.5, 0.5, 0.5]),
        ("idle", IDENTITY, 0, False, [1, 1, 1]),
    ):
        operator = np.eye(3, dtype=complex)
        operator[:2, :2] = (-1j * sign if sign else 1) * matrix(chart)
        operator[2, 2] = -1 if sign else 1
        check(operator, target, marked)
        expected[name] = target
    return expected


def sphere():
    key = receipt(
        SPHERE, "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
    )
    # Extract only the enrollment columns. No electric array is opened.
    with np.load(SPHERE) as d:
        rank, slots, mouths = [], [], []
        for a, b in [(17, 14), (14, 17)]:
            s = d["neighbors"][a].tolist().index(b)
            slots.append(s)
            require(d["primary_rows"][a, 7] & (1 << s), "enrollment")
            lo, hi = map(int, d["primary_rows"][a, 8 + 2 * s : 10 + 2 * s])
            rank.append(lo + 256 * hi)
            mouths.append(int(d["mouths"][a, s]))
        require(
            rank[0] == rank[1] > 0
            and [int(d["reverse"][a, s]) for a, s in zip((17, 14), slots)]
            == slots[::-1],
            "facing enrollments",
        )
    return dict(
        sha256=key, observers=[17, 14], slots=slots, mouths=mouths, rank=rank[0]
    )


def calibration(projectors):
    """Recover the double fringe from the determinant on all signed pulses."""
    reference = None
    for q, sign in product(projectors, (-1, 1)):
        step = pulse(q, sign * np.pi / 6)
        probabilities = []
        for n in range(13):
            gate = np.eye(3, dtype=complex)
            gate[:2, :2] = np.linalg.matrix_power(step, n)
            gate[2, 2] = np.linalg.det(gate[:2, :2])
            probabilities.append(apparatus(gate, [1, -1, 1j])[2])
        if reference is None:
            reference = probabilities
        require(
            max(abs(x - y) for x, y in zip(probabilities, reference)) < TOL,
            "different determinant cycles",
        )
    candidates = []
    for exponent in range(12):
        p = [home_probability(np.cos(np.pi * n * exponent / 6)) for n in range(13)]
        if max(abs(x - y) for x, y in zip(p, reference)) < TOL:
            candidates.append(exponent)
    require(candidates == [1, 11], "clock aliases")
    return dict(
        D_home_n_zero_to_twelve=[round(float(x), 12) for x in reference],
        exponents_mod_12=candidates,
    )


def run():
    manifest = receipt(
        MANIFEST, "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    )
    cert_digest = receipt(
        CERT, "5a2c60a59c2ee4142c04240a2e927866aea42b4ca4a4d26ba7269ae73d427fd5"
    )
    cert = json.loads(CERT.read_bytes())
    turns = frames()
    pairs, projectors = port_checks(turns, cert)
    census = shortest(turns)
    require(
        rotate(turns, TARGET) == Z_TURN
        and not any(c["signed_hits"] for c in census[:3]),
        "selected vertex word",
    )
    return dict(
        release=json.loads(MANIFEST.read_bytes())["release"],
        manifest_sha256=manifest,
        level1=sphere(),
        certificate_sha256=cert_digest,
        weak_quaternions_times_two=turns,
        antipodes=pairs,
        shortest=census,
        selected=TARGET,
        charts=classify(turns, cert[WORDS]),
        D_reference=calibration(projectors),
        occupied_at_17_U_L_D=controls(turns, cert[WORDS]),
        two_vacancies=dict(occupied_at_17=0, occupied_at_14=0, order=None),
        numerical_check_absolute_tolerance=TOL,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="replace the local receipt"
    )
    args = parser.parse_args()
    record = run()
    path = HERE / "chart.json"
    blob = json.dumps(record, indent=2) + "\n"
    if args.write:
        path.write_text(blob)
    else:
        require(path.read_text() == blob, "changed chart receipt")
    print(record["level1"])
    print(record["occupied_at_17_U_L_D"])
    print(
        {
            k: (v["distinct"], v["positive_Z"], v["negative_Z"])
            for k, v in record["charts"].items()
        }
    )
