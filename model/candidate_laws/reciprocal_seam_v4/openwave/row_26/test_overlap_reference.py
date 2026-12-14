"""Triple marginals against the direct native visits and an independent competitor."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial

import numpy as np

from . import overlap_reference as o
from ... import source


def test_archived_path_and_replay():
    data = json.loads(o.OUT.read_bytes())
    assert data == o.read()
    assert data["patch_charge_sha256"] == sha256(o.patch.OUT.read_bytes()).hexdigest()
    row = next(
        r
        for r in json.loads((source.RUNS / "manifest.json").read_bytes())["runs"]
        if r["level"] == 1 and r["seed"] == data["source"]["seed"]
    )
    with np.load(source.RUNS / row["archive"]) as a:
        raw = a["primary_rows"]
        ports, _ = source.native_inputs(a["neighbors"], a["reverse"], raw)
    ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    rank = {(i, j): ranks[i, k] for i, row in enumerate(ports) for k, j in row}
    for i, (a, b) in enumerate(zip(o.PATH, o.PATH[1:])):
        assert rank[a, b] == rank[b, a] == data["priorities"][i]


def test_bounds_from_bracket():
    # Enclose exp(-x) by alternating sums, using test_patch_charge's root bracket.
    s0, s1 = F("0.5500725326"), F("0.5500725327")
    r0, r1 = F("0.3779644730"), F("0.3779644731")
    assert 7 * r0**2 < 1 < 7 * r1**2

    def term(x, n):
        assert 0 < x < 1
        return 8 * sum((-x) ** k / factorial(k) for k in range(n + 1))

    lo = [10, term(s1 * (1 - r0), 15), term(s1 * (1 + r1), 15)]
    hi = [10, term(s0 * (1 - r1), 16), term(s0 * (1 + r0), 16)]
    x, y, z = [a / sum(hi) for a in lo]
    X, Y, Z = [a / sum(lo) for a in hi]
    low, high = (y - Z) * r0, (Y - z) * r1
    alpha = x / 4 - high
    assert 0 < low < high and alpha / 4 > F("0.000699") and y + z > X - 4 * low
    square = high**2 + ((Y + Z - 4 * alpha) / 3) ** 2
    assert (alpha / 4 - F("0.000699")) ** 2 > square * F(4, 25)
    assert min(x / 4, y / 2, z / 2) > F(".096")
    p_min = ((1 - r1) * y + (1 + r0) * z) / 2
    p_max = ((1 - r0) * Y + (1 + r1) * Z) / 2
    assert max((1 - p_min) / 3, p_max) < F(".259")
    assert 24 * min(x / 4, y / 2, z / 2) > 8 * F(".259")


def test_all_marginals_at_both_offsets():
    (ref, uniform, other), (a, b) = o.model()
    for rho in (ref, uniform, other):
        assert abs(np.trace(rho) - 1) < 2e-14
        assert np.max(abs(rho - rho.conj().T)) < 1e-14
        assert np.linalg.eigvalsh(rho).min() > -1e-14
    native = o.patch.a.layer_matrices()
    f, *_ = o.patch.d.setup(native)
    target = sum(
        x * mat
        for x, mat in zip(o.patch.prepare()[1], o.patch.d.branches(f), strict=True)
    )
    flip = np.arange(27).reshape(3, 3, 3).T.ravel()
    for rho, triple in ((ref, target), (uniform, o.patch.a.triple() / 26)):
        assert np.linalg.norm((b @ a) @ rho - rho @ (b @ a)) < 1e-14
        for j in range(3):
            r = rho
            t = triple
            for global_gate, local_gate in zip(
                (a, b, None), (*native, None), strict=True
            ):
                part = o.region(r, j, 3)
                expected = t if j == 1 else t[np.ix_(flip, flip)]
                assert np.linalg.norm(part - expected) < 1e-13
                if global_gate is not None:
                    r = global_gate @ r @ global_gate.conj().T
                    t = local_gate @ t @ local_gate.conj().T
    for j in range(3):
        assert np.linalg.norm(o.region(ref - other, j, 3)) < 1e-13


def test_held_pair_changes_on_competitor():
    # Independent two-colour run, no plane integration. Swaps on the first
    # and third links applied as permutation of tensor axes.
    (ref, uniform, other), _ = o.model(2)
    grid = np.arange(32).reshape([2] * 5)
    record = json.loads(o.OUT.read_bytes())
    for label, rho in (
        ("reference", ref),
        ("one_percent", 0.99 * ref + 0.01 * uniform),
        ("uniform", uniform),
        ("same_triples", other),
    ):
        for j in (0, 2):
            k = grid.swapaxes(j, j + 1).ravel()
            rho = rho + 1j * rho[k, :]
            rho = (rho - 1j * rho[:, k]) / 2
        odd = (1 - np.trace(rho[grid.swapaxes(1, 2).ravel(), :]).real) / 2
        assert abs(odd - record["odd"][label][1][1] / record["unit"]) < 6e-11
    old = record["odd"]["reference"][1][1] / record["unit"]
    assert odd - old > 0.00653
