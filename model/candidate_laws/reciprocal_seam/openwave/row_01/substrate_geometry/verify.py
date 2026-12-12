"""Commissioned coherent pulse comparisons on the seven-stock cell and weak sector."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from numpy.linalg import matrix_power as power

from model.candidate_laws.reciprocal_seam.openwave.row_01.port_quotient.compare import (
    frames,
    primitive,
)

HERE = Path(__file__).resolve().parent
ROW, LAW = HERE.parent, HERE.parents[2]
MANIFEST = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
Z = (4 + 3j) / 5


def check(condition):
    if not condition:
        raise ValueError("source or comparison mismatch")


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)


def checked_bytes(path, digest):
    source = path.read_bytes()
    check(sha256(source).hexdigest() == digest)
    return source


def read(path, digest):
    return json.loads(checked_bytes(path, digest))


def inputs():
    check(read(LAW / "runs/manifest.json", MANIFEST)["release"] == "20261203-electric-seams-v1")
    checked_bytes(LAW / "coupled/make_tables.py",
                  "ac1ca382c1f16e02498db83818384a1c39466edd681db0034de313cc5c29ca00")
    checked_bytes(LAW.parents[1] / "experiments/joined_seam/current_epoch.py",
                  "e84de46ad683e722cade9bac1bf97a3ac47f719b0994b022da370e11850b981d")
    chart = read(ROW / "port_reference/chart.json",
                 "c6eb7ca3b4bdfaee0deed3432be8dec96e87702e034033fe843a45c715209ae7")
    order = read(ROW / "order_stabilizer/readings.json",
                 "c48a6d91b9e60388ba96a66747ce2430d3209ddb800e5430f01ea1f47da0e7d8")
    parent = read(ROW / "primitive_character/returns.json",
                  "a473be674b1c939ff1a032b12f0e7e77c41e6564c9e4c0907335b7de8cb07f09")
    check(all(r["manifest_sha256"] == MANIFEST for r in [order, parent, chart]))
    source, double = order["source"], parent["parent"]
    check([g["edge"] for g in source["gates"]] ==
          [[1569405423, 1569405422], [1569405423, 1569405421]])
    check(double["edge"] == source["gates"][1]["edge"])
    d = double["away"]["changeThirds"]
    check(d != 0 and d == -double["back"]["changeThirds"])
    terms = {}
    for trial in source["trials"]:
        b, away, back = (trial[k] for k in ["birth", "away", "back"])
        i = b["left"]
        check(b["right"] == 9-i and abs(b["amplitudeHalves"]) == 1)
        check((away["left"], away["right"], back["left"], back["right"]) == (0, i, i, 0))
        check(away["changeThirds"] == -back["changeThirds"])
        terms[i, b["coin"]] = F(away["changeThirds"], d)
    check(len(source["trials"]) == 4 and set(terms) == set(product([4, 5], range(2))))
    check(all(terms[i, 0] == terms[i, 1] for i in (4, 5)))
    return chart, [terms[i, 0] for i in (4, 5)]


def balanced_turns():
    """Full code, including vacancy and determinant. Check both directions."""
    ident = np.eye(7)
    for v, w in zip(*frames(), strict=True):
        plus, minus = primitive(v, w)
        for gate, z in [(plus, Z), (minus, Z.conjugate())]:
            u = np.eye(7, dtype=complex)
            u[1:6, 1:6] = gate
            u[6, 6] = np.linalg.det(gate[3:, 3:])
            paths = [ident]*9 + [power(u, 6)] + [power(u, 3)]*3 + [-power(u, -3)]*3
            k = sum(paths) / len(paths)
            close(sum(p.conj().T @ p for p in paths)/16**2, ident/16)
            close(k.conj().T @ k, 25/64 * ident)
            v1 = k * (8/5)
            close(np.linalg.det(v1[1:4, 1:4]), z)
            close(np.linalg.det(v1[4:6, 4:6]), z.conjugate())
            close(v1[6, 6], z.conjugate())
            close(v1[0, 0], 1)
            close(v1.conj().T @ v1, ident)
            # Extra determinant power 360 fixes each old command, fails on synthesis.
            close(u[6, 6]**360, 1)
            close((1 + (v1[6, 6]**360).real)/2, float(home(360)))
            check(home(360) < 1)
            if gate is plus:
                forward = v1
            else:
                close(v1 @ forward, ident)


def signs(chart):
    """Recover the two signed charts from the actual turn axes on the weak sector."""
    _, weak = frames()
    theta = np.pi / 6
    rotation = np.eye(2, dtype=complex)
    for i in chart["selected"]:
        # Opposite weak axes with opposite fifth-turn signs.
        w = weak[i]
        h = np.array([[w[2], w[0] - 1j*w[1]], [w[0] + 1j*w[1], -w[2]]])
        rotation = (np.cos(2*np.pi/5)*np.eye(2) - 1j*np.sin(2*np.pi/5)*h) @ rotation
    # Three negative pulses at each of an antipodal pair give i I.
    for mark, turn in [(1, rotation.conj().T), (2, rotation)]:
        j = np.eye(4, dtype=complex)
        j[1:3, 1:3] = np.exp(3j*theta)*turn
        j[3, 3] = np.linalg.det(j[1:3, 1:3])
        close(j, np.diag([1, -1 if mark == 1 else 1, -1 if mark == 2 else 1, -1]))
        k = (3*np.eye(4) + 1j*j)/4
        close(k.conj().T @ k, 5/8 * np.eye(4))
        yield k / k[0, 0]


def home(n):
    """Exact home rate from the real part of z^n by an independent recurrence."""
    a, b = 2, 8
    for _ in range(abs(n)):
        a, b = b, 8*b - 25*a
    return (1 + F(a, 2*5**abs(n))) / 2


def two_arms(material, counts, phase):
    """A→C translates the link by T and C→A applies the inverse.
    The compensated link phase is evaluated on the translated branch.
    Verify two arbitrary common translation characters, including idle.
    """
    idle = np.eye(3)
    zero = np.zeros_like(idle)
    at_c = material[1:, 1:] @ np.diag([phase**k for k in counts])
    exposure = np.block([[idle, zero], [zero, at_c]])
    for phi in [0, 0.73]:
        translation = np.diag(np.exp(1j*phi*np.array(counts)))
        swap = np.block([[zero, translation.conj().T], [translation, zero]])
        splitter = (np.eye(6) + 1j*swap)/np.sqrt(2)
        result = splitter.conj().T @ exposure @ splitter[:, :3]
        close(result.conj().T @ result, idle)
        yield (abs(result[:3])**2).sum(axis=0)


def copied():
    """Copy all four alternatives on each call. Read the fourfold L mark on D."""
    copies = []
    for path in product(range(4), repeat=4):
        m = path.count(3)
        # On idle and on D each copied path has squared amplitude 1/16 per call.
        copies.append(F(1, 16**4) * (1 + (-1)**m)/2)
    check(sum(copies) == F(1, 4**4) * F(17, 32))


def verify():
    chart, shares = inputs()
    balanced_turns()
    copied()
    upper, lower = signs(chart)
    check(shares == [0, 1])
    print("All 12 seven-stock turns and inverses passed. Measured exchange shares:", *shares)
    print("Extra determinant power 360, return:", float(home(360)))
    # The two old angles accept this split even on a perfect, sharp instrument.
    alias = [-6, 7, 1]
    for result in two_arms(np.diag([1, 1, -1, -1]), alias, -1):
        close(result, 1)
    check(home(24) < 1)
    for result in two_arms(power(lower, 4), alias, Z**4):
        close(result, [float(home(24)), float(home(24)), 1])
    print("Old alias (-6, 7), new weak return:", float(home(24)))
    print("U calls | material U,L,D | compensated U,L,D for U shares 0, 1/4, 1/2, 1")
    for a in [0, 1, 2, 4]:
        material = power(upper, a) @ power(lower, 4-a)
        close(material, np.diag([1, Z**-a, Z**(a-4), Z**-4]))
        material_only = [home(i) for i in (a, 4-a, 4)]
        columns = [",".join(map(str, material_only))]
        for counts in [(0, 4, 4), (1, 3, 4), (2, 2, 4), (4, 0, 4)]:
            for result in two_arms(material, counts, 1):
                close(result, list(map(float, material_only)))
            rates = [home(i-j) for i, j in zip([a, 4-a, 4], counts, strict=True)]
            for result in two_arms(material, counts, Z):
                close(result, list(map(float, rates)))
            columns.append(",".join(map(str, rates)))
        print(a, *columns, sep=" | ")
    print("Success on four flags:", F(5, 8)**4, "Copied paths:", F(1, 4)**4)


if __name__ == "__main__":
    verify()
