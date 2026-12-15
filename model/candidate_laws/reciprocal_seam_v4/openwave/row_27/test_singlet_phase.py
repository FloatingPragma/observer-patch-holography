"""Independent direct pulse and blank readings at all four stops."""

import json
import numpy as np

from ... import charts
from . import singlet_phase as s


def test_signed_contrast():
    rows = s.report()["records"]
    assert json.loads(s.OUT.read_bytes()) == s.report()
    for name, expected in (("I", -449), ("A", -701)):
        early, late = [rec for key, rec in rows.items() if key.startswith(name)]
        assert early["slope"] == [f"{expected}/125440", "0"]
        assert early["determinant"] == 0
        assert late["determinant"] > 0
        assert (late["determinant"] > late["determinant_error_at_1e_4"]) == (
            name == "A"
        )
        # Same +pi/2 pulse, separate copies stopped on the two receiver visits.
        a, c = [p for p, _ in early["blank_subtracted_plus_minus"]]
        b, d = [p for p, _ in late["blank_subtracted_plus_minus"]]
        assert abs(a * d - b * c) > 1e-4 * sum(map(abs, (a, b, c, d))) + 2e-8


def test_direct_pulses():
    model = s.source
    w, words, _, _ = model.basis()
    scale = np.linalg.inv(w.T @ w)
    x, y, den = model.preparation()
    rho = (
        np.array(
            [
                np.asarray(a / (42 * den), float)
                + 1j * np.asarray(b / (42 * den), float)
                for a, b in (x, y)
            ]
        )
        @ scale
    )
    keys = words @ 3 ** np.arange(8, -1, -1)
    # Rotate the common basis so P is colour 0. Every registered Q has a
    # known overlap. Cross-colour entries vanish by total counts.
    rays = charts.booked_generators()[:, :3, :3]
    overlaps = np.einsum("ij,kji->k", rays[0], rays).real
    assert min(overlaps) < 1e-12 and max(overlaps) > 0.999
    for sender, receiver, last in [("H", "I", 3), ("F", "A", 8)]:
        src, dst = map(model.LABELS.index, (sender, receiver))
        for tag in [1, 1j, -1j]:
            pulse = np.where(words[:, src, None] == 0, tag, 1)
            columns = w * pulse
            for j, edge in enumerate((model.VISITS * 2)[: last + 8], 1):
                i, k = map(model.LABELS.index, edge)
                perm = words.copy()
                perm[:, [i, k]] = perm[:, [k, i]]
                swap = np.searchsorted(keys, perm @ 3 ** np.arange(8, -1, -1))
                columns = (columns + 1j * columns[swap]) / (1 + 1j)
                if j not in (last, last + 8):
                    continue
                values = []
                for colour in range(3):
                    a = columns[words[:, dst] == colour]
                    values.append(np.einsum("ijk,kj->i", rho, a.conj().T @ a).real)
                alpha, beta, gamma = values
                np.testing.assert_allclose(beta, gamma, rtol=0, atol=1e-14)
                measured = beta[:, None] + (alpha - beta)[:, None] * overlaps
                terms = np.asarray(
                    s.response(sender + ("G" if sender == "H" else "B") + receiver, j),
                    float,
                )
                predicted = (
                    np.array([[1 / 3], [0]])
                    + (terms @ np.array([1 - tag.real, tag.imag]))[:, None]
                    * (3 * overlaps - 1)
                    / 2
                )
                np.testing.assert_allclose(measured, predicted, rtol=0, atol=1e-14)
