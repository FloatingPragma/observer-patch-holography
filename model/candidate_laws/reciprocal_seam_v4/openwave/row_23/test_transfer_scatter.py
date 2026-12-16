"""Independent finite paths and interior residuals for the two-body solution."""

import json
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from . import transfer_scatter as s


def test_stored_rates_and_controls():
    def check(x, y):
        if isinstance(x, list):
            for a, b in zip(x, y, strict=True):
                check(a, b)
        elif isinstance(x, dict):
            assert x.keys() == y.keys()
            for key in x:
                check(x[key], y[key])
        elif isinstance(x, float):
            assert abs(x - y) < 1e-10
        else:
            assert x == y

    data = s.report()
    check(data, json.loads(s.OUT.read_text()))
    for native, control in zip(data["panels"][::2], data["panels"][1::2], strict=True):
        for n, c in zip(native["tests"], control["tests"], strict=True):
            assert abs(n["held"][0] - c["held"][0]) < 1e-12
            assert n["held"][1] - c["held"][1] > 0.011
            assert n["transmit"] > 14 * c["transmit"]
            assert max(n["inverse_norm"], c["inverse_norm"]) < 23
    lo, hi = data["panels"][0]["tests"]
    assert lo["step"] == hi["step"] == 4
    assert hi["transmit"] > 15 * lo["transmit"]
    eps = 34e-8
    assert (1 + eps) ** 8 - 1 < 0.000003
    err = 23 * sqrt(2) * 5 * eps / (1 - 23 * sqrt(2) * 2 * eps)
    assert err * (2 + err) < 0.00012


def test_registered_turns_with_both_orders_and_control_phase():
    table = json.loads(s.edge.OUT.read_text())
    for f in (-1, 0):
        sites, src, start = s.edge.pair.source(f)
        labels = dict.fromkeys(sites, 0) | {sites[0]: 5, sites[1]: 4}
        g = s.edge.Sector(src.edges, labels, src.fluxes[start])
        cells = [
            tuple(sites.index(g.owners[w.index(t)]) for t in (5, 4)) for w in g.words
        ]
        lower, u = s.edge.pair.gates(f)
        d = (2 * f + 3) / 36
        for fee in (0, pi / 2):
            step = np.eye(56, dtype=complex)
            for parity, layer in enumerate(g.layers):
                both = [abs(i - j) == 1 and min(i, j) % 2 == parity for i, j in cells]
                step = expm(-1j * (g._generator(layer) + fee * np.diag(both))) @ step
            turn, _ = s.contact(cells, step, lower, u)
            np.testing.assert_allclose(
                turn, np.exp(-1j * fee) * lower, atol=1e-13, rtol=0
            )
            reduced = step * np.exp(2j * g.electric[0])
            np.testing.assert_allclose(
                s.pilot_sweep(cells, lower, u, d, turn), reduced, atol=1e-13, rtol=0
            )
            for row in table["panels"]:
                if row["field"] == f:
                    check_wave(row, cells, lower, u, d, reduced, turn)


def check_wave(row, cells, lower, u, d, step, turn):
    # Reconstruct the full finite interior nullspace, without the two
    # contact-matching equations or the even/odd defect decomposition.
    m = row["matched"]
    h = np.exp(1j * (pi - m["n"] / 18))
    lam = np.exp(-1j * (row["frequency"] + d))
    waves = list(s.modes(lower, u, h, lam, m["lower_pitch"]))

    def plane(root, left):
        z, w, alpha, beta = waves[root]
        return np.array(
            [
                alpha[i % 2]
                * beta[j % 2]
                * z ** (i // 2)
                * w ** (j // 2)
                * int((i < j) == left)
                for i, j in cells
            ]
        )

    idx = [n for n, (i, j) in enumerate(cells) if 0 < i < 7 and 0 < j < 7]
    residual = (step - lam * np.eye(len(step)))[idx]
    defect = residual @ np.column_stack([plane(j, j >= 2) for j in range(4)])
    incoming = residual @ plane(1, True)
    observed, _, rank, _ = np.linalg.lstsq(defect, -incoming, rcond=None)
    assert rank == 4 and np.linalg.norm(defect @ observed + incoming) < 1e-11
    prop = defect[:, 1:3]
    trial = np.linalg.lstsq(prop, -incoming, rcond=None)[0]
    assert np.linalg.norm(prop @ trial + incoming) > 1e-5
    solution, _ = s.solve(waves, lower, u, lam, turn)
    np.testing.assert_allclose(
        observed, np.r_[solution[1, :2], solution[0, 2:]], rtol=0, atol=1e-11
    )
