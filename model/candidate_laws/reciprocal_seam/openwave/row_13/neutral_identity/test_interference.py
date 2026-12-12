"""Two timing alternatives, including the radiation on failure outputs."""

import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.neutral_identity import (
    measure as s,
)


def test_two_coherent_timings():
    t, C, A, *_ = s.source.chart(1)
    model = s.src.prior.loc.Field(C.toarray(), A, t.seams, 1)

    # An extra wait before the route gives a dark difference port
    # on vacuum but a nonzero command on each one-quantum line.
    p = abs((1 - model.phase) / 2) ** 2
    assert np.min(p) > 0
    assert np.max(abs(p - np.sin(np.angle(model.phase) / 2) ** 2)) < 1e-14
    data = json.loads((s.HERE / "result.json").read_bytes())
    moves = [ij for path in data["carriage"] for ij in s.word(path)]
    for k, low in enumerate(s.arms(s.ORIGIN)):
        codes = np.zeros(80, dtype=int)
        codes[list(s.C0)] = 1
        codes[list(s.ORIGIN)] = 4
        codes[list(low)] = 5
        d = np.zeros(26, complex)
        for i, j in moves:
            a, b = sorted([i, j])
            delta = s.Q[codes[b]] - s.Q[codes[a]]
            d = model.phase * d + delta * model.write[:, t.seams.index((a, b))]
            codes[a], codes[b] = codes[b], codes[a]
        z = np.array([d, model.phase * d]).T
        inner = z.conj().T @ z
        norm = inner[0, 0].real
        kernel = np.exp(-norm) * np.expm1(inner)
        # Independent expansion in positive occupation counts.
        series = np.zeros_like(inner)
        term = np.ones_like(inner) * np.exp(-norm)
        for n in range(1, 20):
            term *= inner / n
            series += term
        assert np.max(abs(series - kernel)) < 1e-14
        small, big = np.linalg.eigvalsh(series)
        assert small > (0.0058 if k < 2 else 0.083)
        assert big <= 2
        assert 2 / small < (345 if k < 2 else 25)
        # Identical displacements must be combined before taking a bound.
        same = np.full((2, 2), 1 - np.exp(-norm))
        assert abs(np.linalg.eigvalsh(same)[0]) < 1e-15
