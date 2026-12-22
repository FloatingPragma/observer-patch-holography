"""Cross-check one physical sphere donor, its reversible orbital connection, and scalar-charge alternatives."""

import cmath
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import acos, cos, log, pi, sin, sqrt
from pathlib import Path
from random import Random
import sys

OW = (
    Path(sys.argv[1]).resolve()
    if __name__ == "__main__" and len(sys.argv) > 1
    else Path(__file__).resolve().parents[2]
)
G = OW / "row_01/gauge_flux"
SOURCE = OW / "row_04/sphere_coincidence/formation.json.gz"
RAW = G / "counts.json.gz"
ID = (1.0, 0.0, 0.0, 0.0)


def load(p):
    with gzip.open(p, "rt") as f:
        return json.load(f)


def dot(v, w):
    return sum(x * y for x, y in zip(v, w))


def cross(v, w):
    x, y, z = v
    a, b, c = w
    return (y * c - z * b, z * a - x * c, x * b - y * a)


def norm(a):
    return sqrt(dot(a, a))


def inverse(q):
    return (q[0], *(-x for x in q[1:]))


def mul(left, right):
    t = left[0] * right[0] - dot(left[1:], right[1:])
    v = cross(left[1:], right[1:])
    return (t, *(left[0] * right[i] + right[0] * left[i] + v[i - 1] for i in (1, 2, 3)))


def vector(q, v):
    return mul(mul(q, (0.0, *v)), inverse(q))[1:]


def ports(phi):
    return [
        (0, 1, phi),
        (1, phi, 0),
        (-1, -phi, 0),
        (0, -1, -phi),
        (1, -phi, 0),
        (phi, 0, 1),
        (-phi, 0, -1),
        (-1, phi, 0),
        (0, 1, -phi),
        (phi, 0, -1),
        (-phi, 0, 1),
        (0, -1, phi),
    ]


PHI = (1 + sqrt(5)) / 2
ORBITALS = ports(1 - PHI)
EDGES = [
    (i, j)
    for i, j in combinations(range(12), 2)
    if abs(sum((x - y) ** 2 for x, y in zip(ports(PHI)[i], ports(PHI)[j])) - 4) < 1e-10
]


@cache
def turn(a, b):
    u, v = ORBITALS[a], ORBITALS[b]
    axis = tuple(
        -pi / 5 * (sqrt(2) * (x + y) / 4 + z / 4) for x, y, z in zip(u, v, cross(u, v))
    )
    length = norm(axis)
    if length < 1e-14:
        return ID
    return (cos(length / 2), *(x * sin(length / 2) / length for x in axis))


@cache
def corrected(a, b):
    q, t = turn(a, b), inverse(turn(b, a))
    phase = 1 if dot(q, t) >= 0 else -1
    mid = tuple(x + phase * y for x, y in zip(q, t))
    return tuple(x / norm(mid) for x in mid)


def loop(edges, operator):
    phase = ID
    for left, right in edges:
        phase = mul(operator(left, right), phase)
    return phase


def stock():
    excerpt = next(
        c for c in load(SOURCE)["levels"]["12"]["cells"] if c["cell"] == 4029
    )
    tape = {k: bytes.fromhex(v) for k, v in excerpt["cell_bytes_hex"].items()}
    assert int.from_bytes(tape["internal"][:2], "little") % 4096 == 8
    ops = []
    for sw in (0, 1):
        bits = int.from_bytes(
            tape["internal"][2:6] if sw == 0 else tape["internal2"][:4], "little"
        )
        for i in range(30) if sw == 0 else reversed(range(30)):
            if 3 in EDGES[i] and (bits >> i) & 1:
                ops.append(EDGES[i])
        for i, peer in enumerate(excerpt["peers"]):
            if peer["port"] == 3:
                gate = (
                    (3, peer["peer_port"])
                    if 4029 < peer["peer_cell"]
                    else (peer["peer_port"], 3)
                )
                bits = tape["external" if sw == 0 else "external2"][i]
                ops.extend(gate for j in range(4) if (bits >> j) & 1)
    return vector(loop(ops, turn), (1.0, 0.0, 0.0))


def paths(faces):
    cyc = [list(zip(f, (*f[1:], 3))) for f in faces]
    for z in sorted({x for f in faces for x in f if x != 3}):
        yield f"backtrack/{z}", [(3, z), (z, 3)], []
    for i, j in combinations(range(5), 2):
        yield f"exchange/{i}-{j}", cyc[i] + cyc[j], cyc[j] + cyc[i]
        yield f"same/{i}-{j}", cyc[i] + cyc[j], cyc[i] + cyc[j]


def predicted(ray, one, two, op):
    x = vector(loop(one, op), ray)
    y = vector(loop(two, op), ray)
    return (1 - dot(x, y) ** 2) / 2


def p_flux(f, q, delta, sharp):
    return branch_probabilities(f, q, delta, sharp)[3]


def branch_probabilities(flux, q, delta, sharp):
    # The matched background rays factor from the three location words. The extra
    # localized plate touches address 1 just after the first surviving sign.
    bank = [[1 + 0j, 0j, 0j]]
    failures = []
    for index, (a, b, angle) in enumerate(((0, 1, flux), (1, 2, 0.0), (2, 0, 0.0))):
        survivors = []
        failed = 0.0
        phase = cmath.exp(1j * q * angle)
        for stock in bank:
            crossed = list(stock)
            crossed[a], crossed[b] = phase.conjugate() * stock[b], phase * stock[a]
            failed += sum(abs((x - y) / 2) ** 2 for x, y in zip(stock, crossed))
            passed = [(x + y) / 2 for x, y in zip(stock, crossed)]
            if index == 0:
                passed[1] *= cmath.exp(1j * delta)
            if sharp:
                survivors.extend(
                    [
                        [x if i == j else 0j for i, x in enumerate(passed)]
                        for j in range(3)
                    ]
                )
            else:
                survivors.append(passed)
        bank = survivors
        failures.append(failed)
    return [*failures, *(sum(abs(v[i]) ** 2 for v in bank) for i in range(3))]


def reviewer_challenge():
    assert (
        sha256(RAW.read_bytes()).hexdigest()
        == "ffe6fd1e285e3ba6d3e9a777fba392517c05f853765e3cf9dd0dfbb1277a77ab"
    )
    assert (
        sha256(SOURCE.read_bytes()).hexdigest()
        == "417096da06d82981ba0088e27aa6ad47a8eddbd3fb2ce178bcd9ae26d21053aa"
    )
    bank = load(RAW)
    assert bank["source"] == [12, 4029, 3]
    ray = stock()
    hits = []
    middles = []
    direction = []
    for face in bank["faces"]:
        cyc = list(zip(face, (*face[1:], 3)))
        rotor = loop(cyc, corrected)
        angle = 2 * acos(rotor[0])
        middles.append(angle)
        direction.append(tuple(x / norm(rotor[1:]) for x in rotor[1:]))
    sine = [norm(cross(a, b)) for a, b in combinations(direction, 2)]
    assert min(middles) > 0.01 and max(middles) < pi - 0.01 and min(sine) > 0.01
    for a, b in EDGES:
        assert abs(abs(dot(corrected(b, a), inverse(corrected(a, b)))) - 1) < 1e-13
    for label, a, b in paths(bank["faces"]):
        p = predicted(ray, a, b, turn)
        p_mid = predicted(ray, a, b, corrected)
        hits.append((label, p, p_mid))
        for lab in bank["labs"]:
            _, good, bad = lab["native"][label]
            n = good + bad
            assert abs(bad / n - p) <= sqrt(log(2 * 8192 / 0.01) / (2 * n))
    # Likelihood equivalence across all six dispositions, both lab stations and all path gauges.
    maxdiff = 0.0
    compare = []
    for lab in bank["labs"]:
        n = bank["flux_starts"]
        for wire in ("primary", "rechart", "reversed_flux"):
            for k in range(17):
                theta = (-1 if wire == "reversed_flux" else 1) * k * pi / 4
                q1 = cos(theta)
                q9 = cos(9 * theta)
                maxdiff = max(maxdiff, abs(q1 - q9))
                for q, mode in ((1, "delayed"), (1, "sharp")):
                    actual = lab["matter"][f"{wire}/{k}/{q}/{mode}"]
                    for test in (0, 0.5, -1, 1, 2, 9):
                        if mode == "sharp" or test in (-1, 1, 9):
                            predicted_bins = branch_probabilities(
                                theta, test, 0, mode == "sharp"
                            )
                            assert max(
                                abs(y / n - v) for y, v in zip(actual, predicted_bins)
                            ) < sqrt(log(2 * 8192 / 0.01) / (2 * n))
    assert maxdiff < 2e-14
    for ix, seed in enumerate((913021, 913033)):
        rng = Random(seed)
        for name, theta, delta in (("mesh8", pi / 8, 0.0), ("signed", pi / 2, pi / 2)):
            for q in (-1.0, 1.0, 9.0):
                for sharp in (False, True):
                    prob = p_flux(theta, q, delta, sharp)
                    n = 2**16
                    clicks = sum(rng.random() < prob for _ in range(n))
                    radius = sqrt(log(2 * 8192 / 0.01) / (2 * n))
                    assert abs(clicks / n - prob) <= radius
                    compare.append((ix, name, q, sharp, clicks, n))
    print(
        "Native exact probability range for backtracks",
        min(h[1] for h in hits[:5]),
        max(h[1] for h in hits[:5]),
    )
    print(
        "Reversible midpoint face angles",
        min(middles),
        max(middles),
        "axis-pair sines",
        min(sine),
        max(sine),
    )
    active = [r for tag, _, r in hits if tag.startswith("exchange/")]
    print(
        "Corrected face-order difference on this localized ray",
        min(active),
        max(active),
    )
    for name in ("mesh8", "signed"):
        for q in (-1.0, 1.0, 9.0):
            h = [v[4] for v in compare if v[1:4] == (name, q, False)]
            print("Independent delayed checks", name, q, h, "/65536")
    print("Raw custody", sha256(RAW.read_bytes()).hexdigest())
    return hits, compare


if __name__ == "__main__":
    reviewer_challenge()
