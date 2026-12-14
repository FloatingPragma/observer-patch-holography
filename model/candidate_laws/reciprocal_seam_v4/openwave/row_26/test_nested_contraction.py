import json
from itertools import product

import numpy as np

from . import nested_contraction as m
from .history_check import compare


def direct(rho):
    eig = np.linalg.eigvalsh(rho)
    assert eig.min() > -1e-13
    kept = eig[eig > 1e-12]
    return float(-kept @ np.log(kept))


def test_independent_entropy_and_control():
    r = m.read()
    compare(
        r,
        json.loads(m.OUT.read_bytes()),
        ("inner_branches", "returns", "outer_peak_fraction"),
    )
    f = m.h.h.family
    states, _ = f.inputs()
    for row in r["trials"]:
        t = row["percent"] / 100
        rho = (1 - t) * states["reference"] + t * states["uniform"]
        small = f.o.region(rho, 1, 3)
        for name, source in [("inner", small), ("outer", rho)]:
            assert abs(direct(source) - row[name]["entropy"] / m.UNIT) < 1e-8
    weak = r["trials"][1]
    assert weak["inner"]["change"][0] > 77000
    assert weak["outer"]["change"][0] > 459000
    assert r["full_minus_half"]["inner"][0] > 0 > r["full_minus_half"]["outer"][1]
    assert r["measured_area"] is r["measured_proper_volume"] is None


def test_peak_and_perturbed_inversions():
    mat, c = m.h.calibration()
    W = np.linalg.inv(mat[:, m.h.STOPS])
    src = json.loads(m.h.h.OUT.read_bytes())

    def rates(name):
        return np.array(src["trials"][name]["returns"])[m.h.STOPS] / src["unit"]

    a, b = rates("reference"), rates("uniform")
    rank = np.rint((a @ W) * np.exp(c))
    assert m.slope(a @ W, b @ W, rank, 0.5027) > 0 > m.slope(a @ W, b @ W, rank, 0.5028)
    for t in [0, 0.01, 0.5, 1]:
        base = a + t * (b - a)
        p = base @ W
        info = m.calibrated(p, rank, W[1:])
        for corner in product((-m.EPS, m.EPS), repeat=9):
            perturbed = (base + np.array((0, *corner))) @ W
            assert (
                abs(m.entropy(perturbed, rank) * m.UNIT - info["entropy"])
                < info["error"]
            )
