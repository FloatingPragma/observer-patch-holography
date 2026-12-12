"""A binary flux thermometer with a two-moment bound and a held control."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, erfc, floor, log, sqrt
from pathlib import Path

from mpmath import iv
import numpy as np
from scipy.optimize import brentq

from model.candidate_laws.reciprocal_seam.openwave.row_28.passive_field import (
    measure as passive,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.reachable.boundary import (
    read as reach,
)


HERE = Path(__file__).resolve().parent
N = 2**20
CUT = 0.7
# Four intervals, at least 99% joint coverage under independent replicas.
ERROR = sqrt(log(800) / (2 * N))


def binary(variance):
    return erfc(CUT / sqrt(2 * variance))


def certificate(m1, m2):
    """Outward bounds. Only the two measured blocks enter."""

    def moment(m):
        return Q((m[0, 0] + m[1, 1] - m[0, 1] - m[1, 0]) / 2)

    mean, second = moment(m1), moment(m2)
    tilted = second / mean
    lower2 = mean**2 / (tilted * (36 - tilted))
    upper2 = mean / (36 - mean)
    assert 0 < lower2 < upper2
    with_precision = iv.dps
    try:
        iv.dps = 45
        lo, hi = [
            iv.sqrt(iv.mpf(v.numerator) / v.denominator) for v in (lower2, upper2)
        ]
        beta = iv.sqrt(iv.pi * 2 * iv.mpf("1.6309682414"))
        z = iv.exp(iv.pi * beta / 3)
        warm = lo * (z + 1) / (z - 1)
        bound = (3 / iv.pi) * iv.log((hi + lo) / (hi - lo))
        assert lo.a > iv.mpf("0.48249").b and hi.b < iv.mpf("0.49131").a
        assert warm.a > iv.mpf("0.51750").b
        assert bound.a > iv.mpf("4.4938").b
        assert (beta / bound).b < iv.mpf("0.7124").a
        assert ((bound / beta) ** 2).a > iv.mpf("1.970").b
        return dict(
            moments=[str(mean), str(second)],
            ground_squared=[str(lower2), str(upper2)],
            beta_forecast=round(float(beta.mid), 8),
            beta_floor=round(float(bound.mid), 8),
            warm_floor=round(float(warm.mid), 8),
            click_ground_max=round(binary(float(hi.mid)), 8),
            click_warm_min=round(binary(float(warm.mid)), 8),
        )
    finally:
        iv.dps = with_precision


def pilot():
    chart = reach.charts(1)
    c = np.zeros((len(chart.seams), chart.faces))
    a = np.array(chart.areas, dtype=float)
    for j, col in enumerate(chart.curl):
        for i, sign in col.items():
            c[i, j] = sign
    scaled = c / np.sqrt(a)
    k, axes = np.linalg.eigh(scaled.T @ scaled)
    assert abs(k[0]) < 1e-12 and 0 < k[1] < k[-1] < 9
    k, axes = k[1:], axes[:, 1:]
    theta = np.arccos(1 - k / 18)
    omega = np.sqrt(k - k**2 / 36)
    rng = np.random.default_rng(2026120113)
    records, controls = [], []
    for beta in (np.inf, sqrt(np.pi * 2 * 1.6309682414)):
        # Generate raw magnetic readings from both independent c5 quadratures.
        # On the heated control populate the normal modes thermally.
        factor = 1 / np.tanh(beta * theta / 2)
        pvar = factor * (omega + (k / 6) ** 2 / omega) / 2
        cov = (axes * pvar) @ axes.T
        for i, j in [(4, 5), (4, 7)]:
            assert a[i] == a[j] == 1
            (edge,) = set(chart.curl[i]) & set(chart.curl[j])
            v = (cov[i, i] + cov[j, j] - 2 * cov[i, j]) / 6
            count = int(rng.binomial(N, binary(v)))
            weights = (axes[i] - axes[j]) ** 2 / 2
            assert abs(weights.sum() - 1) < 1e-12

            def forecast(b):
                f = np.sqrt(k / (36 - k)) / np.tanh(b * theta / 2)
                return binary(weights @ f)

            def inverse(p, outward):
                if p <= forecast(np.inf):
                    return None
                root = brentq(lambda b: forecast(b) - p, 1e-5, 1000)
                return outward(root * 1e5) / 1e5

            assert abs(binary(v) - forecast(beta)) < 1e-12
            p = count / N
            assert p + ERROR > forecast(np.inf)
            if np.isfinite(beta):
                # Give only the lowest or the strongest line extra noise.
                power = weights * np.sqrt(k / (36 - k))
                if j == 5:
                    choices = [
                        (line, (v - power.sum()) / power[line])
                        for line in [0, int(power.argmax())]
                    ]
                    controls = [
                        dict(index_from_one=ix + 1, occupation=round(float(e / 2), 9))
                        for ix, e in choices
                    ]
                for mimic, (line, extra) in zip(controls, choices, strict=True):
                    fake = binary(power.sum() + extra * power[line])
                    if j == 5:
                        assert abs(fake - binary(v)) < 1e-12
                    mimic[f"faces_{i}_{j}"] = round(fake, 8)
            records.append(
                dict(
                    preparation="c5" if np.isinf(beta) else "heated",
                    seam=list(map(int, chart.seams[edge])),
                    faces=[i, j],
                    clicks=count,
                    ground_forecast=round(forecast(np.inf), 8),
                    beta_interval=[inverse(p + ERROR, floor), inverse(p - ERROR, ceil)],
                )
            )
    return dict(samples=records, single_line_controls=controls)


def record():
    assert (
        sha256((reach.loop.RUNS / "manifest.json").read_bytes()).hexdigest()
        == reach.loop.MANIFEST
    )
    owners, seam, m1, m2, _, _ = passive.local()
    return dict(
        release=passive.routes.RELEASE,
        complete_manifest=reach.loop.MANIFEST,
        manifests=passive.routes.survey.PRIOR["manifests_sha256"],
        ports=passive.PORTS,
        owners=owners,
        seam=list(seam),
        level202=certificate(m1, m2),
        level1=pilot(),
        copies_per_bank=N,
        click_half_width=round(ERROR, 9),
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
