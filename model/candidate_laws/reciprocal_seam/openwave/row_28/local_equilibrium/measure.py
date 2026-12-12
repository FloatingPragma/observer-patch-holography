"""Two quadrature costs and one possible continuation on the recorded quiet cap."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import sympy as sp
from mpmath import iv

from model.candidate_laws.reciprocal_seam.openwave.row_28.passive_field import (
    measure as cap,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.reference_entropy.measure import (
    enclose,
)

HERE = Path(__file__).resolve().parent


def moments():
    cols, n, _ = cap.routes.survey.restore()
    # G (e0-e1), then (G-G A^-1 G/36)(e0-e1) on all reached faces.
    g = sp.Matrix(
        [
            [sum(x * col.get(e, 0) for e, x in c.items()) for c in cols[:7]]
            for col in cols
        ]
    )
    assert all(sum(g.col(i)) == 0 for i in range(7))
    v = g.col(0) - g.col(1)
    assert all(x == 0 for x in v[7:])
    ainv = sp.diag(*(sp.Rational(6, j) for j in n))
    z = v - (g * ainv[:7, :7] * v[:7, :]) / 36
    mu = (z[0] - z[1]) / 2
    var = z.dot(ainv * z) / 2 - mu**2
    assert var > 0
    return Q(mu), Q(var), [[i, str(c), n[i]] for i, c in enumerate(z) if c]


def box(x):
    return iv.mpf(x.numerator) / x.denominator


def record(archive=None):
    prior = cap.record(archive)
    mu, var, entries = moments()
    a, b = iv.sqrt(box(mu)), iv.sqrt(iv.mpf(27) / 4)
    c = box(var) / (a * b * (a + b))
    loss = c / (a + c)
    assert loss.a > iv.mpf("0.01510").b
    k = iv.sqrt(box(Q(prior["four_nu_squared"][1])))
    gap = iv.ln((k + 1) / (k - 1))
    beta = (1 + k) * gap / 2 * 3 / iv.pi
    area = 2 * iv.mpf("1.6309682414")
    thermal = iv.sqrt(iv.pi * area)
    assert thermal.b < beta.a
    return {
        **{
            key: prior[key]
            for key in (
                "release",
                "manifests",
                "ports_sha256",
                "owners",
                "shared_seam",
                "four_nu_squared",
            )
        },
        "face_response_corners": entries,
        "mean_square_frequency": str(mu),
        "variance_square_frequency": str(var),
        "local_cost_ratio_upper_ppb": enclose(1 - loss)[1],
        "relative_error_margin_lower_ppb": enclose(loss / (2 - loss))[0],
        "minimal_packet_inverse_temperature_lower_nanocomparisons": enclose(beta)[0],
        "one_face_assignment_inverse_temperature_planck_billionths": enclose(thermal),
        "compatible_tick_upper_billionths_planck": enclose(thermal / beta)[1],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    print(json.dumps(record(parser.parse_args().archive), indent=2))
