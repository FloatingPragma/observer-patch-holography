"""Independent checks of the placement inverse and the phase decoder."""

import json

import numpy as np
import pytest
import sympy as sy

from . import rail_masked as m
from .rail_layers import positive
from .rail_motion import distances


def test_replay():
    r = json.loads(json.dumps(m.make()))
    assert r == m.read("rail_masked")
    for arm, floor in zip(
        m.GROUPS, [(22780360, 13365009), (27542483, 20907598)], strict=True
    ):
        vals = r["separation"][arm]
        for name, n, f in zip(("single", "pair"), (11, 55), floor, strict=True):
            assert vals[name]["placements"] == n
            assert sy.Rational(vals[name]["seven_min_gap"]) > sy.Rational(5, 10**9)
            assert vals[name]["ten_projected_separation"]["floor_times_1e12"] == f


def measured():
    r = m.read("rail_masked")
    _, K = m.rt.prior()
    K.extend(
        m.decode(m.read("rail_trains")["returns"][str(n)]["table"]) for n in (12, 13)
    )
    return [sy.zeros(8, 9)] + [
        x[10:, list(m.ACTIVE)].col_join(m.decode(u))
        for x, u in zip(K[1:], r["outer_calibration"], strict=True)
    ]


def test_nuisance_and_extra_shift():
    # With one further unreported shift, the same nine dates lose every distinction.
    T = measured()
    C = m.decode(m.read("rail_masked")["charge_code"])
    terms = list(m.read("rail_masked")["release"]["example_increments"].values())
    for n, name in enumerate(m.GROUPS):
        A = m.train(T, name, 9)
        L = 54 * sy.Matrix.hstack(*([sy.eye(9)] * 4)) * A.inv(method="DM")
        rows = range(4 * n, 4 * n + 4)
        N = sy.Matrix.vstack(
            *(
                sy.Matrix.hstack(*((T[t - j] - T[t - j - 1])[i, :] for j in range(4)))
                for i in rows
                for t in range(4, 13)
            )
        )
        assert N[:, :27] == m.noise(A) and N.to_DM().rank() == 36
        for r in terms:
            Z = m.decode(r["reports"])[4 * n : 4 * n + 4, :]
            assert m.labels(m.decode_word(L, Z, C)) == r["terminal_check"]
            # With a fourth arbitrary shift add the exact difference to an alternate placement.
            delta = N.inv(method="DM") * A[:, :9] * (C[:, 1] - C[:, 2]) / 54
            assert L * N * delta == C[:, 1] - C[:, 2]


def test_blind_fft_and_rank():
    r = m.read("rail_masked")["release"]
    code = np.array(list(r["ordered_pair_codes"].values()))
    assert len(set(map(tuple, code))) == 55
    results = []
    for arm in m.GROUPS:
        rec = r["arms"][arm]
        y = np.asarray(rec["phase_ratios_real"]) + 1j * np.asarray(
            rec["phase_ratios_imag"]
        )
        out = np.fft.fft2(y.reshape(13, 13, 7), axes=(0, 1)) / 169
        p = out[tuple(code.T)]
        np.testing.assert_allclose(p, r["common_distribution"], atol=1e-12, rtol=0)
        assert np.max(abs(p.sum(axis=0) - 1)) < 1e-12
        # Restore probability one after decimal rounding. Translations of a
        # barycentre are covariant only for normalized weights.
        p = p / p.sum(axis=0)
        X = m.coordinates(rec["calibration"])
        mid = p.real.T @ np.array([(X[i] + X[j]) / 2 for i, j in m.PAIRS])
        np.testing.assert_allclose(mid, rec["material"]["centres"], atol=1e-9, rtol=0)
        results.append(distances(mid))
        # Independently check the lower bound on the rounded coordinates in rationals.
        S = sy.Matrix(
            [[sy.Rational(str(z)) for z in v] for v in rec["material"]["centres"]]
        )
        A = S[1:, :] - sy.ones(6, 1) * S[:1, :]
        assert len(positive(A.T * A - sy.Rational(1568, 10000) ** 2 * sy.eye(3))) == 3
        y[0, 2] += 0.1
        with pytest.raises(ValueError):
            m.invert_modes(y, code.T)
    np.testing.assert_allclose(*results, atol=2e-12, rtol=0)
