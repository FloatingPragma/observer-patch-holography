"""Check the bound against the archived prices and possible correlations."""

import json
import numpy as np
from . import robust


def test_prices():
    saved = json.loads((robust.HERE / "robust.json").read_bytes())
    assert saved == robust.run()
    assert saved["family_tail"] < 1.72e-6
    archive = json.loads((robust.HERE / "result.json").read_bytes())
    for panel, first, count in (("quiet", 240191, 12), ("repeat", 580347, 24)):
        rows = [archive["cases"][f"L2-{first + 1000 * i}"] for i in range(count)]
        report = saved["panels"][panel]
        assert report["eligible"] == report["starts"] == count
        for meter in robust.METERS:
            out = report[meter]
            data = np.array(
                [
                    [
                        [r[p][meter][k] for k in ("value", "se")]
                        for p in ("first", "mid")
                    ]
                    for r in rows
                ]
            )
            value, error = data.transpose(2, 0, 1)
            # Worst-case mixed variance occurs at a vertex of the box.
            mean = value.min(axis=1).mean()
            cap = np.linalg.norm(error.max(axis=1)) / count
            np.testing.assert_allclose(
                [mean, cap, mean - 5 * cap],
                [out["mean_minimum"], out["error_cap"], out["lower"]],
            )
            np.testing.assert_allclose(
                out["circulating_lower"],
                out["lower"] - archive["panels"][panel]["gauss"],
            )
            # The residual comparison must use the very same mixture.
            for rho in (-1.0, 0.0, 1.0):
                t = np.linspace(0, 1, count)
                a = (1 - t) * error[:, 0]
                b = t * error[:, 1]
                mixed = ((1 - t) * value[:, 0] + t * value[:, 1]).mean()
                sd = np.sqrt(np.sum(a * a + b * b + 2 * rho * a * b)) / count
                assert mean <= mixed + 1e-13 and sd <= cap + 1e-13
        assert report["joint"]["circulating_lower"] > 0


def test_switching_control():
    # Each globally fixed price is positive on average. Different choices
    # in two settlements can destroy that conclusion.
    def pair(x, y):
        return dict(
            first=dict(joint=dict(value=x, se=0.1)),
            mid=dict(joint=dict(value=y, se=0.2)),
            gauss=0,
        )

    out = robust.bound([pair(9, -1), pair(-1, 9)], "joint")
    assert out["mean_minimum"] == -1 and out["lower"] < 0
