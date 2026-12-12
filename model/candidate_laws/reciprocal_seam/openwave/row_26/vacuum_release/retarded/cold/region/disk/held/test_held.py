"""Cross-check held readings and the scope of the information comparison."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import resolution

HERE = Path(__file__).resolve().parent


def test_direct_without_rotation_reduction():
    pytest.importorskip("flint")
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held import (
        weigh,
    )
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.test_disk import (
        independent,
        entropy,
    )

    pts, U, X, Y = independent(2)
    with weigh.ctx.workdps(75):
        k = weigh.d.kernels(24, 2)
        for sector in [(0, 1), (1, 1), (3, -1)]:
            v = weigh.s.basis(1, *sector)
            fields = [weigh.laplace(x) for x in v]
            if not fields:
                continue
            M = weigh.survey(2, sector, k, fields)
            coeff = np.arange(1, len(v) + 1)[:, None]
            want = coeff.T @ np.array(M.tolist(), float) @ coeff
            z = (
                U.T
                @ np.array([[f.get(tuple(p), 0) for f in fields] for p in pts])
                @ coeff
            )
            gain = z @ z.T / 18

            def measured(h):
                # The mixed terms are odd under reversal of one quadrature,
                # hence give no first derivative at the blank.
                return entropy(X + h * gain / 4, Y + h * gain * 9)

            delta = 1e-10
            est = (measured(delta) - measured(-delta)) / (2 * delta)
            np.testing.assert_allclose(
                est / (np.pi * np.sqrt(6)), want.item(), rtol=1e-5
            )


def test_all_drives():
    for period, sectors in json.loads((HERE / "readings.json").read_text()).items():
        assert (
            sum(v["size"] * (2 if k[0] in "12" else 1) for k, v in sectors.items())
            == 37
        )
        for sector in sectors.values():
            assert 0.9738 < sector["free"]["lower"] < sector["free"]["upper"] < 1.009
        assert max(z["local"]["ends"][-1]["estimate"] for z in sectors.values()) > 1.19
        assert max(z["loss_over_first"]["lower"] for z in sectors.values()) > 1.01
        one = sectors["0,1"]["single"]
        assert one["work"] == 3.5
        records = json.loads((HERE / "smooth.json").read_text())[period]
        for i, record in records["readings"].items():
            if i == "1":
                assert abs(record["meter_over_work"] * 3.5 - one["from_disks"]) < 1e-12
                assert abs(record["small"]["scaled_entropy"] - one["smaller"]) < 1e-12
            if int(i) >= 5:
                assert abs(record["meter_over_work"] - 1) < 0.05
            assert record["free_over_work"] - 1 < record["upper_excess"]


def test_classical_noise_bound():
    # One deliberately asymmetric allocation of signal between mode pairs.
    e = np.array([0.4, 4.0])
    for p in (0.001, 0.01, 0.1):
        for budget in (1, 2):
            weights = [p / 2, 1 - p, p / 2]
            divergence = 0
            for k in (-1, 0, 1):
                for j in (-1, 0, 1):
                    x = e / budget
                    exponent = (
                        x
                        / 2
                        * ((k + j) ** 2 / (1 + p * x) - (k - j) ** 2 / (1 - p * x))
                    )
                    divergence += (
                        weights[k + 1]
                        * weights[j + 1]
                        * np.prod(np.exp(exponent) / (1 - (p * x) ** 2))
                    )
            assert 0 < np.log(divergence) <= resolution.finite_gap(p, e.sum(), budget)
    with pytest.raises(ValueError):
        resolution.finite_gap(0.5, 4, 1)


def test_rate_and_radial_controls():
    for t in resolution.run().values():
        assert t["flat_minimum_error"] > 246
        assert t["disks"]["8"]["half_slope_requires_p_below"] < 1e-54
        assert t["disks"]["16"]["half_slope_requires_p_below"] < 3e-108
        for r in t["disks"].values():
            a, b = r["area_loss_if_calibrated"]
            assert a > 1.36 * b
        # A changed radial delay of the necessary size cancels the
        # predicted volume discrepancy even at nonconstant opacity.
        s = np.linspace(
            t["disks"]["8"]["entropy_slope"], t["disks"]["16"]["entropy_slope"]
        )
        for optical, shifted in [(0, False), (1.5 * s, True)]:
            thickness = -s / 2 + optical
            assert bool(np.allclose(-s + thickness, 0)) == shifted
