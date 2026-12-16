"""Checks of the unmodified paired guide at rest and at a reserved pitch."""

import json

from flint import acb, acb_mat, arb, ctx
from itertools import product
import numpy as np
import pytest

from . import pair_action as p
from .test_branch_ratio import apply as full_line_step


@pytest.mark.parametrize("field", [-1, 0])
def test_dispersion_coefficients(field):
    c = p.coefficients(field)
    with ctx.workprec(128):
        a, b, x, y = [c[k] for k in ("lower_q2", "upper_q2", "lower_q4", "upper_q4")]
        assert a > b > 0 and x * b - y * a > 0
        assert c["ratio_slope"] > arb(".144" if field else ".495")
        assert c["mismatch_floor"] > arb(".0566" if field else ".1708")
        assert c["offset_slope"] > arb(".35" if field else "3.9")
        assert c["inferred_lower"] < c["gap"] < c["inferred_upper"]
        assert c["inferred_lower"] > 0
        assert c["centre_q2"] < 0 and c["centre_q4"] < 0
        assert c["wave_q4"] < arb("-.016") and c["wave_q4"] > arb("-.045")
        assert c["speed_squared"] > arb(".198") and c["speed_squared"] < arb(".2")
        # For the conditional common-zero assignment, even the signs disagree.
        assert a * a + 2 * c["inferred_lower"] * x > arb(".026")
        assert b * b + 2 * c["inferred_upper"] * y < arb("-.059")
    assert p.coefficients(-1)["speed_squared"] > p.coefficients(0)["speed_squared"]


def test_no_discarded_tail_or_vacant_rank():
    # Apply the certified operators at the edge of the trial truncation.
    # At least one nonzero exit, even for a single occupied edge placement.
    for f in (-1, 0):
        with ctx.workprec(100):
            apply = p.exact_ops(f)
            for r in (-p.b.R, p.b.R):
                v = {(0, r): 1}
                out = apply(v, 0)
                assert 0 < sum(
                    abs(z) ** 2 for (_, j), z in out.items() if abs(j) > p.b.R
                )
                assert abs(p.norm(out) - 1) < arb("1e-23")
                for n in (1, 2, 3, 4):
                    w = apply(v, n)
                    assert p.norm(w) * p.factorial(n) < arb(".71")


def test_held_open_line_residual():
    # Independent one-layer updates at the held pitch, including all exits.
    with ctx.workprec(128):
        g = arb.pi() / 4
        for f in (-1, 0):
            d = arb(2 * f + 3) / 36
            lower = (acb_mat([[g, -g], [-g, g + d]]) * acb(0, -1)).exp()
            upper = (acb_mat([[g, -g], [-g, g]]) * acb(0, -1)).exp()
            for sign in (-1, 1):
                off, rays = p.b.lines(f, sign * 0.04)
                pitch = arb.pi() + arb(sign) / 25
                assert 0 < off[0] < off[1] < 0.98
                assert off[1] - off[0] > 0.03
                for w, ray in zip(off, rays.T, strict=True):
                    v = dict(
                        zip(
                            product(range(2), map(int, p.b.OFFSETS)),
                            map(lambda t: acb(complex(t)), ray),
                            strict=True,
                        )
                    )
                    out = full_line_step(v, lower, upper, pitch)
                    phase = acb(0, -arb(float(w)) - d).exp()
                    assert sum(
                        abs(out.get(k, 0) - phase * v.get(k, 0)) ** 2
                        for k in v.keys() | out.keys()
                    ) < arb("1e-20")


def test_rest_fringe():
    for f in (-1, 0):
        record = p.gap_readout(f)
        rates, norms = np.asarray(record["rates"]), np.asarray(record["norms"])
        z = p.b.Z.conj() @ (rates * norms).T / 4
        assert min(abs(z)) > 0.044
        assert abs(record["half_angle"] - float(p.coefficients(f)["gap"])) < 1e-11
        assert abs(z[2] - z[1] ** 2 / z[0]) < 1e-12
        # Marking which branch was prepared removes all interference.
        marked = np.tile((rates * norms).mean(1)[:, None], (1, 4))
        assert max(abs(marked @ p.b.Z.conj())) < 1e-15


def test_predictions_and_signed_controls():
    data = p.result()
    receipt = json.loads(p.OUT.read_bytes())
    assert data["sites"] == receipt["sites"]
    assert (
        data["manifest"] == receipt["manifest"] and data["source"] == receipt["source"]
    )
    for row, old in zip(data["panels"], receipt["panels"], strict=True):
        assert row["field"] == old["field"]
        for k, v in row["coefficients"].items():
            tol = 0.001 if k.endswith("q6") else 2e-7
            assert abs(v - old["coefficients"][k]) < tol
        for k, v in row["at_rest"].items():
            np.testing.assert_allclose(v, old["at_rest"][k], rtol=0, atol=1e-10)
        for test, saved in zip(row["probes"], old["probes"], strict=True):
            assert test["q"] == saved["q"]
            assert abs(test["q"]) == 0.04
            np.testing.assert_allclose(test["pitch"], test["q"], rtol=0, atol=1e-10)
            for key in ("pitch", "drift", "increment"):
                np.testing.assert_allclose(test[key], saved[key], rtol=0, atol=1e-10)
            for key, v in test["prediction"].items():
                assert abs(v - saved["prediction"][key]) < 1e-10
            for port, reference in zip(test["ports"], saved["ports"], strict=True):
                for k, v in port.items():
                    np.testing.assert_allclose(v, reference[k], rtol=0, atol=1e-10)
                weights = np.asarray(port["norms"])
                quad = (
                    (np.array([*port["rates"], port["neighbour"]]) * weights)
                    @ p.b.Z.conj()
                    / 4
                )
                assert min(abs(quad)) > 0.14
                assert abs(quad[2] - quad[1] ** 2 / quad[0]) < 1e-10
            leading = abs(test["increment"] - test["prediction"]["leading"])
            improved = abs(test["increment"] - test["prediction"]["increment"])
            assert leading > 1.15e-6 and improved < 1.1e-7
            assert leading > improved * (80 if row["field"] else 22)
            assert test["drift"] < -1.25e-6
            assert abs(test["drift"] - test["prediction"]["drift"]) < 4e-8
