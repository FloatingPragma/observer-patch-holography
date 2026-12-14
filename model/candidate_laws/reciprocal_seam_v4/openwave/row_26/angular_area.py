"""Fixed-volume area from independent arcs and radial lengths. Geometry is pending."""

from fractions import Fraction as F
import json
from math import log, pi, sqrt
from pathlib import Path

from . import six_radii as source

OUT = Path(__file__).with_suffix(".json")
RADII = (1, 2, 3)


def volume_bounds(radii, steps):
    """Enclose 3V/(4π) from ordered, monotone shells. All inputs are intervals."""
    if len(radii) != len(steps) + 1 or not steps or tuple(radii[0]) != (0, 0):
        raise ValueError("A centre and one radius per step are required")
    if any(lo < 0 or lo > h for lo, h in (*radii, *steps)):
        raise ValueError("Invalid interval")
    low = high = 0
    for (a, b), (c, d), (lo, h) in zip(radii[:-1], radii[1:], steps, strict=True):
        if b >= c or lo == 0:
            raise ValueError("Shell spacing unresolved")
        low += 3 * lo * a * a
        high += 3 * h * d * d
    return low, high


def single_shell(value, error, third):
    """B' from F(5/7) ± error, with a supplied uniform |F'''| bound."""
    if min(error, third) < 0:
        raise ValueError("Negative uncertainty")
    estimate = F(21, 25) * value
    width = F(21, 25) * error + F(2, 441) * third
    return estimate - width, estimate + width


def common_gain(rows):
    """Intersect j³ B' = 3κD for exact D and independent B' intervals.

    Return the closure of feasible κ > 0, or None for inconsistency.
    A zero-only dataset leaves the upper endpoint unbounded.
    """
    low, high = 0, None
    for j, d, (lo, h) in rows:
        if j <= 0 or h < lo:
            raise ValueError("Invalid radius or gain interval")
        if not d:
            if not lo <= 0 <= h:
                return None
            continue
        a, b = sorted(F(j**3, 3) * v / d for v in (lo, h))
        low = max(low, a)
        high = b if high is None else min(high, b)
        if high <= 0 or high < low:
            return None
    return low, high


def rational(x):
    y = F(float(x)).limit_denominator(144)
    assert abs(float(y) - x) < 1e-13
    return y


def predictions():
    saved = json.loads(source.OUT.read_text())
    chart = source.chart()
    assert saved["chart"] == chart
    trials = saved["trials"]
    unit = saved["unit"]
    ref = trials["dephased"]
    launches = dict(source.launches())
    rows = {}
    for name, rho in launches.items():
        delta = rho - launches["dephased"]
        data = trials[name]
        q, flux, p, _, _ = source.scores(delta)
        assert max(abs(flux)) < 1e-13
        q = list(map(rational, q))
        q2, flux2, p2, _, _ = source.scores(delta, 0)
        assert max(abs(q2 - q)) < 1e-13 and max(abs(flux2)) < 1e-13
        pressure = list(map(rational, (p + p2) / 2))
        for key, values in (("q", q), ("pressure", pressure)):
            assert all(
                abs(x * unit - (a - b)) <= 1
                for x, a, b in zip(values, data[key], ref[key], strict=True)
            )
        D = [
            6 * sum(max(j * j - F(2 * i - 5, 2) ** 2, 0) * v for i, v in enumerate(q))
            for j in RADII
        ]
        assert [d * unit for d in D] == data["moments"]
        assert [
            round(unit * log(2) * d / (2400 * j)) for j, d in zip(RADII, D, strict=True)
        ] == data["local_entropy_slopes"]
        rows[name] = {
            "delta_q": q,
            "total": sum(q),
            "delta_pressure": pressure,
            "summed_pressure_A_B": [rational(p.sum()), rational(p2.sum())],
            "D": D,
            "required_B_prime_over_kappa": [
                3 * d / j**3 for j, d in zip(RADII, D, strict=True)
            ],
        }
    return chart, rows


def interpolate(x, y):
    """Polynomial through the origin and three positive abscissae, exact."""
    c = [F(0)] * 3
    if len(x) != 3 or len(set(x)) != 3 or min(x) <= 0:
        raise ValueError("Need three distinct positive samples")
    for xi, yi in zip(x, y, strict=True):
        a, b = [v for v in x if v != xi]
        factor = F(yi) / (xi * (xi - a) * (xi - b))
        for k, w in enumerate((a * b, -a - b, 1)):
            c[k] += factor * w
    return c


def radial_control(targets):
    # r(ℓ)/ℓ = 1+t sum a_k (ℓ/L)^(2k). Radial lapse and length fixed.
    c = interpolate([j * j for j in RADII], targets)
    a = [-v * F(2 * k + 3, 3 * (2 * k + 1)) for k, v in enumerate(c, 1)]
    positions = [F(j, 2) ** 2 for j in (1, 3, 5)]
    arcs = [sum(v * x**k for k, v in enumerate(a, 1)) for x in positions]
    assert interpolate(positions, arcs) == a
    bound = sum((2 * k + 1) * abs(v) * 9**k for k, v in enumerate(a, 1))
    return {
        "target_B_slopes": targets,
        "radius_coefficients": a,
        "relative_arc_slopes_at_half_steps": arcs,
        "bound_on_abs_drdl_minus_one_per_abs_t": bound,
    }


def controls(rows):
    # Artificial geometries only. Include a reversed source and the zero arm.
    scale = F(1, 1000)
    e = scale / 100

    def readings(substitute):
        for name, row in rows.items():
            for j, d in zip(RADII, row["D"], strict=True):
                use = substitute.get(name, name)
                v = scale * rows[use]["required_B_prime_over_kappa"][j - 1]
                yield j, d, (v - e, v + e)

    # g1-g0 = d[-r³(1-r²)^4/11]/dr inside 1 and zero outside.
    # Both preparations have the same radial distance to every exterior shell.
    coeff = [F(-3, 11), F(20, 11), F(-42, 11), F(36, 11), -1]

    def integral(power, stop):
        return sum(
            c * stop ** (2 * i + 3 + power) / (2 * i + 3 + power)
            for i, c in enumerate(coeff)
        )

    return {
        "synthetic_kappa": scale,
        "unchanged_radial_times": radial_control(
            [scale * v for v in rows["inner"]["required_B_prime_over_kappa"]]
        ),
        "B_prime_error": e,
        "recovered_interval": common_gain(readings({})),
        "replace_middle_by_inner": common_gain(readings({"middle": "inner"})),
        "no_geometric_response": common_gain(readings(dict.fromkeys(rows, "dephased"))),
        "same_exterior_delta_length": integral(0, F(1)),
        "delta_length_halfway": integral(0, F(1, 2)),
        "delta_volume_over_4pi": integral(2, F(1)),
    }


def trace_control(rows):
    """Test the specific duration-as-trace dictionary on the same source changes."""

    def coefficients(name):
        r = rows[name]
        q, s = r["total"], sum(r["delta_pressure"])
        return q, s, (q - s) / 8  # integrated phase per count in units of pi

    a, b = coefficients("inner"), coefficients("outer")
    assert a == (F(1, 3), 0, F(1, 24)) and b == (F(5, 6), F(1, 2), F(1, 24))
    target = log(2) / (400 * pi)
    z = 28 * target / (pi + sqrt(pi**2 + 336 * target**2))

    def residual(row):
        q, s, k = row
        return target * (q / z - s * z) - pi * k

    return {
        "G2_required_L_alpha": target,
        "trace_required_L_alpha": pi / 8,
        "ratio": pi / (8 * target),
        "minimax_L_over_tau_at_G2": z,
        "inner_outer_residuals_per_count": [residual(a), residual(b)],
    }


def receipt():
    chart, rows = predictions()
    key = "required_B_prime_over_kappa"
    ratios = [
        a / b for a, b in zip(rows["inner"][key], rows["middle"][key], strict=True)
    ]
    return {
        "chart": chart,
        "source": "six_radii.json",
        "radii_over_L": RADII,
        "source_and_conditional_predictions": rows,
        "inner_over_middle": ratios,
        "mathematical_controls_only": controls(rows),
        "conditional_scale_test": trace_control(rows),
        "independent_geometry_readings": None,
        "physical_stress_per_score": None,
        "ordinary_area_calibration": None,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), default=str, indent=2) + "\n")
