"""Test the restricted no-count identification without using the pixel area."""

from decimal import Decimal as D, localcontext
import json

import numpy as np

from model.cosmology import PLANCK_LENGTH, PI, C, MPC
from ..acoustic_scale import project


def compare():
    projection = json.loads(project.SAVED.read_text())
    assert (
        projection["script_sha256"]
        == project.sha256(
            project.SAVED.with_name("project.py").read_bytes()
        ).hexdigest()
    )
    z, names, original, forest = project.read_bao()
    with localcontext() as ctx:
        ctx.prec = 48
        n = 20 * 4**202
        ceiling = D(2).ln() / 2
        curvature = 3 * PI / (n * ceiling * PLANCK_LENGTH**2)
        rate = C * (curvature / 3).sqrt() * MPC / 1000
        result = dict(
            hypothesis="No-count channel exhausts horizon entropy, Level 202",
            lambda_floor_m_inverse_squared=float(curvature),
            H_vacuum_floor_km_s_Mpc=float(rate),
        )
        for label, (y, cov) in (("DR2", original), ("replacement", forest)):
            # Round projection outwards by much more than its printed precision.
            u = D(str(projection[label]["product_km_s"][1])) + D(".001")
            data = dict(
                maximum_ruler_Mpc=float(u / rate),
                minimum_nats_at_147_05=float(ceiling * (rate * D("147.05") / u) ** 2),
            )
            # These examples are chosen after inspection. They test
            # compatibility of the endpoint, never estimate its amplitude.
            for ruler, m in [(147.05, 0.275), (145, 0.285)]:
                yhat = project.predicted_distance_ratios(
                    z, names, m, float(rate) * ruler / np.sqrt(1 - m)
                )
                residual = yhat - y
                chi2 = float(residual @ np.linalg.solve(cov, residual))
                data[f"ruler_{ruler}_matter_{m}_chi2"] = round(chi2, 6)
                assert (chi2 < 22.36203249) == (ruler == 145 or label == "DR2")
            result[label] = data
    return result


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
