"""Integer and rational checks for the full Level 202 independent preparation."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from model.cosmology import C, MPC, PI, PLANCK_LENGTH
from model.executable_model.spherical_carrier import COSMOLOGICAL_CARRIER

from ..acoustic_scale import project

HERE = Path(__file__).resolve().parent
LIMIT = 1024
N = COSMOLOGICAL_CARRIER.cells


def log_floor(x):
    """Lower bound via log(x) = 2 atanh((x-1)/(x+1)), x >= 1."""
    a = Q(x - 1, x + 1)
    assert 0 <= a < 1
    return sum(2 * a**k / k for k in range(1, 22, 2))


def proof():
    assert N == 20 * 4**202
    assert COSMOLOGICAL_CARRIER.census()["base_edge_links"] > 3 * LIMIT
    vertices = N // 2 + 2
    p = 1 - Q(15, 16) ** 2
    x = 5 * p
    # At most V * 6 * 5^(k-2)/(2k) embedded simple k-cycles.
    c = Q(vertices * 6, 50 * N)
    assert c < Q(61, 1000) and x < 1
    long = N * c * x ** (LIMIT + 1) / ((LIMIT + 1) * (1 - x))
    assert long < Q(1, 10**104)
    stretch = Q(6, 5)
    area_lower = Q(43, 100)
    assert 16 * area_lower**2 < 3
    # Bounding-box estimate after stretching the cone into the plane.
    assert stretch / (8 * area_lower) < Q(35, 100)
    cover = c * Q(35, 100) * (x / (1 - x) ** 2 - x - 2 * x * x)
    assert cover < Q(55, 1000)
    # All the interiors of cycles using one fixed edge lie in a single disk.
    lip = 3_000_000
    disk = Q(22, 7) * (stretch * LIMIT / 2) ** 2 / (stretch * area_lower)
    assert disk < lip
    # Probabilities for changes of a single bond, owner load and charge.
    giant = Q(93, 100)
    single = Q(7, 10)
    exponents = [
        2 * (Q(7, 100) - cover) ** 2 * N**2 / (Q(3, 2) * N * lip**2),
        2 * (Q(5, 7) - single) ** 2 * giant * N,
        2 * (Q(2, 5) - Q(1, 3)) ** 2 * single * giant * N,
    ]
    # For at least one third rare charges, each word has mass < exp(-.570N).
    info = single * giant * (log_floor(Q(5, 3)) + log_floor(3) / 3)
    assert info > Q(57, 100)
    # If a fixed-count class has fewer than exp(.56N) words, bound the
    # mass of all such classes by (N+1)^2 exp(-.01 N).
    assert N + 1 < 2**410
    exponents.append(Q(N, 100) - 820)
    assert min(exponents) > 400
    # e > 2.7, so 4 exp(-400) and the long-cycle risk total < 10^-100.
    assert 4 * Q(10, 27) ** 400 + long < Q(1, 10**100)
    return dict(
        owners=str(N),
        long_cycle_probability_upper=float(long),
        short_cycle_expected_cover_fraction_upper=float(cover),
        minimum_large_component_fraction=float(giant),
        maximum_local_disk_owners=int(Q(35, 100) * LIMIT**2),
        single_word_information_lower_per_owner=float(info),
        log_alphabet_lower_per_owner=0.56,
        exceptional_probability_upper="1e-100",
    )


def sky():
    """Compare the conditional upper edge with actual distance likelihoods."""
    ref = json.loads(project.SAVED.read_text())
    assert (
        ref["script_sha256"]
        == project.sha256(
            project.SAVED.with_name("project.py").read_bytes()
        ).hexdigest()
    )
    z, names, direct, replacement = project.read_bao()
    with localcontext() as ctx:
        ctx.prec = 48
        curvature = 3 * PI / (N * D(".56") * PLANCK_LENGTH**2)
        rate = C * (curvature / 3).sqrt() * MPC / 1000
        result = dict(
            conditional_maximum_lambda_per_m2=float(curvature),
            conditional_maximum_vacuum_rate_km_s_Mpc=float(rate),
        )
        assert rate < D("47.16")
        for label, (data, cov) in (("DR2", direct), ("replacement", replacement)):
            low = D(str(ref[label]["product_km_s"][0])) - D(".001")
            assert rate * D("147.05") < low
            y = project.predicted_distance_ratios(
                z, names, 0.3, float(rate) * 180 / np.sqrt(0.7)
            )
            residual = y - data
            score = float(residual @ np.linalg.solve(cov, residual))
            assert score < 22.36203249
            result[label] = dict(
                minimum_ruler_Mpc=float(low / rate),
                chi2_at_upper_rate_ruler_180_matter_030=round(score, 6),
            )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable the assertion checks")
    print(json.dumps(dict(preparation=proof(), geometry=sky()), indent=2))
