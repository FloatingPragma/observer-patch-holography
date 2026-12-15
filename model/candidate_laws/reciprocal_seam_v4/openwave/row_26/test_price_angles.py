"""Replay each exchange and each two-bit branch in a colour-word frame."""

from itertools import product
import json

import numpy as np
import sympy as sp

from . import price_angles as m


def test_exact_sector_transfer_and_error():
    # Columns are the symmetric, mixed and alternating triples.
    cw = sp.Matrix([[0, sp.Rational(3, 2), 3], [0, sp.Rational(3, 4), 0]])
    blank = sp.Matrix([sp.Rational(437, 600), sp.Rational(281, 2560)])
    moments = sp.Matrix.hstack(m.caps.A, m.caps.W)
    assert m.MAP * cw + blank * sp.ones(1, 3) == (m.caps.SPLIT * moments).T
    table = [
        m.MAP * sp.Matrix([u + 2 * v, (u - v) ** 2])
        for u, v in product(range(2), repeat=2)
    ]
    spans = [max(row) - min(row) for row in zip(*table, strict=True)]
    assert spans == [sp.Rational(425, 1800), sp.Rational(363, 7680)]
    assert 3**75 > 2**113


def test_unmarked_means_and_sequential_controls():
    out = m.report()
    assert json.loads(m.OUT.read_text()) == json.loads(json.dumps(out, default=str))
    n = m.n
    raw, words, *_ = n.basis()
    frame, r = np.linalg.qr(raw)
    unit = np.eye(42)
    edges = ("DG", "GH", "GI", "BC", "CD", "BF", "DE", "AB")
    power = 3 ** np.arange(8, -1, -1)
    odd = {}
    for edge in edges:
        i, j = map(n.LABELS.index, edge)
        w = words.copy()
        w[:, [i, j]] = w[:, [j, i]]
        idx = np.searchsorted(words @ power, w @ power)
        odd[edge] = (unit - frame.T @ frame[idx]) / 2
    turn = {e: unit - (1 + 1j) * odd[e] for e in edges}
    f = np.linalg.multi_dot([turn[e] for e in reversed(edges)])
    (x, y), _, den = n.preparation()
    blank = (
        r
        @ ((np.asarray(x, float) + 1j * np.asarray(y, float)) / (42 * den))
        @ np.linalg.inv(r)
    )
    axes = np.asarray(m.caps.u.axes()["drive_for_unit_step"], float)
    for k, end in enumerate(("GHI", "BFA")):
        forecast = out["per_unit"][end]
        weights = axes[:, 2 * k : 2 * k + 2] @ np.array([113, -75]) / 188
        delta = np.zeros_like(blank)
        for w, power in zip(weights, (f, f @ f @ f, -1j * f, -1j * f @ f), strict=True):
            y = (power + power.conj().T) / 2
            delta += w * (y - unit * np.trace(y) / 42) / 42
        for sign in (-1, 1):
            rho = blank + sign * delta
            assert np.linalg.eigvalsh(rho).min() > 0
            ref = blank.copy()
            for edge in edges:
                gate = turn[edge]
                rho = gate @ rho @ gate.conj().T
                ref = gate @ ref @ gate.conj().T
                assert (
                    abs(
                        np.trace(odd[edge] @ (rho - ref))
                        - sign * float(forecast["active"][edge])
                    )
                    < 2e-14
                )
                if edge not in m.PAIR:
                    continue
                # Run all four measured branches on an independent copy.
                a, b = odd[edge], odd[m.PAIR[edge]]
                v = turn[m.PAIR[edge]]
                probs = []
                for p, q in product((unit - a, a), (unit - b, b)):
                    branch = q @ v @ p
                    probs.append(np.trace(branch @ rho @ branch.conj().T))
                pred = np.array(forecast["switches"][edge]["bits"], float)
                np.testing.assert_allclose(
                    probs,
                    np.array(out["blank_bits"], float) + sign * pred,
                    atol=2e-14,
                    rtol=0,
                )
            np.testing.assert_allclose(rho, blank + sign * delta, atol=2e-14, rtol=0)
    bfa = out["per_unit"]["BFA"]
    assert max(bfa["active"].values()) < -sp.Rational(49, 10**6)
    # The other pair has a changed raw sign, but neither moment changes.
    assert bfa["active"]["GH"] < 0 and bfa["switches"]["GH"]["moments"] == [0, 0]
    assert m.caps.equal_volume()["da"] == str(bfa["switches"]["BF"]["moments"][0])
