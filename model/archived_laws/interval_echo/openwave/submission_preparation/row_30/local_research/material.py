"""Record-level finite corrections and the independently calibrated open ends."""

from math import asin, atan2, ceil, cos, floor, pi, sin, sqrt, tan

from . import acquisition as acq

Span = acq.Span


def positive_image(box, transform):
    return Span(transform(box.lo), transform(box.hi))


def fixed(x):
    return Span(x, x)


def critical_weight(line, bench):
    remaining = bench["a"] - bench["b"]
    acq.reader.require(
        remaining.lo <= 0 <= remaining.hi, "Critical phase gap does not include zero"
    )
    allowable = sin(max(-remaining.lo, remaining.hi) / 2) ** 2
    raw = line["phase"].half().sine().square() - Span(0, allowable)
    return raw / line["q"].half().sine().square()


def material(bench, reference, v0, scale):
    a, b, time = (bench[key] for key in ("a", "b", "time"))
    d = a - b
    acq.reader.require(0 < d.lo < d.hi < 0.125, "Nonzero isolated gap is not resolved")
    v = v0 * (a.sine() * b.sine()) / (reference["a"].sine() * reference["b"].sine())
    slope = v * positive_image(d, lambda x: x / sin(x)) / time.square()
    cotangent = Span(cos(a.hi) / sin(a.hi), cos(a.lo) / sin(a.lo))
    linear = (v0 - v0 * cotangent * d) / time.square()
    return dict(
        d=d,
        v=v,
        v0=v0,
        slope=slope,
        linear=linear,
        scale=scale,
        time=time,
        mass=(d / time).scale(scale),
        macro_gap=d.scale(scale),
    )


def exact_frequency(q, data):
    d, v, t, scale = (data[k] for k in ("d", "v", "time", "scale"))
    z = d.half().sine().square() + v * q.half().sine().square()
    frequency = positive_image(z, lambda z: 2 * asin(sqrt(z))) / t
    return frequency.scale(scale)


def negative_remainder(q, data):
    d, v, v0, t, L = (data[k] for k in ("d", "v", "v0", "time", "scale"))
    k = q.scale(L)
    z0 = sin(d.hi / 2) ** 2
    zmax = z0 + v.hi * sin(q.hi / 2) ** 2
    time_remainder = v.hi**2 / (8 * (1 - zmax) ** 2)
    # d*cot(d) <= 1 and 1 - d*cot(d) is bounded by d^2 / 3
    # with the explicit sine denominator below. Both lattice terms are signed.
    mass_times_speed_lo = v0.lo * (d.lo**2 / 3 - d.lo**4 / 30) * k.lo**2 / t.hi**2
    mass_times_speed_hi = v0.hi * d.hi**2 * k.hi**2 / (3 * (1 - d.hi**2 / 6) * t.lo**2)
    lattice_lo = (v.lo * (1 / 12 - q.hi**2 / 360) - time_remainder) * (
        q.lo**4 * L**2 / t.hi**2
    )
    lattice_hi = v.hi / (12 * (1 - z0)) * (q.hi**4 * L**2 / t.lo**2)
    assert lattice_lo >= 0
    return Span(-mass_times_speed_hi - lattice_hi, -mass_times_speed_lo - lattice_lo)


def boundary_read(q, bench, data, n):
    a, b = bench["a"], bench["b"]
    u = positive_image(a.half(), tan)
    v = positive_image(b.half(), tan)
    plus = v / u
    uv = u * v
    minus = Span(-uv.hi, -uv.lo)
    # The open-end phase is increasing in ordinary q and each endpoint diagonal.
    assert -1 < minus.lo and plus.hi < 1

    def phase(k, eta):
        return atan2(sin(k), cos(k) - eta)

    lo = ((n - 1) * q.lo + phase(q.lo, plus.lo) + phase(q.lo, minus.lo)) / pi - 1e-12
    hi = ((n - 1) * q.hi + phase(q.hi, plus.hi) + phase(q.hi, minus.hi)) / pi + 1e-12
    rank_low, rank_high = ceil(lo), floor(hi)
    acq.reader.require(
        1 <= rank_low == rank_high <= n,
        "Measured endpoint phase does not resolve one rank",
    )
    q_d = rank_low * pi / (n + 1)
    shift = Span(q_d - q.hi, q_d - q.lo)
    scale, d, v, t = (data[key] for key in ("scale", "d", "v", "time"))
    shift_bound = pi / (2 * (n + 1))
    assert q_d < pi / 2
    omega_cap = scale / t.lo * v.hi * sin(q_d) / sin(d.lo) * shift_bound
    return dict(
        ordinal_interval=[lo, hi],
        boundary_rank=rank_low,
        dirichlet_q=q_d,
        q_dirichlet_minus_fringe=shift.bounds(),
        universal_q_shift_upper=shift_bound,
        macro_frequency_shift_upper=omega_cap,
        dirichlet_prediction=exact_frequency(fixed(q_d), data).bounds(),
    )


def common_drift(data, ref_time, mu, v0, k):
    # Native analytic clock branch, including both complete swaps and every
    # private wait. Use the count interval for the physical critical time.
    rho = (0.5 * float(acq.terms.A) / (4 * float(acq.terms.C))) ** 2
    clock_drift = data["d"].hi / float(acq.terms.C) * rho / (1 - rho)
    tau = ref_time.lo
    macro = data["macro_gap"]
    mass_drift = max(abs(macro.lo**2 - mu**2), abs(macro.hi**2 - mu**2)) / tau**2
    mass_drift += 2 * macro.hi**2 * clock_drift / tau**3
    d = data["d"].hi
    a = float(acq.terms.A)
    speed_drift = v0.hi * (d * cos(a) / sin(a) + d**2 / (3 * (1 - d**2 / 6))) / tau**2
    speed_drift += 2 * v0.hi * clock_drift / tau**3
    return k.hi**2 * speed_drift + mass_drift, clock_drift


def compare(
    record, bench, materials, n, reference_speed_sq, reference_gap, reference_time
):
    q, omega = record["q"], record["omega"]
    k = q.scale(materials["scale"])
    own = exact_frequency(q, materials)
    tangent = materials["mass"] + materials["slope"] * k.square() / materials[
        "mass"
    ].scale(2)
    linear = materials["mass"].square() + materials["linear"] * k.square()
    residual = omega.square() - linear
    allowance = negative_remainder(q, materials)
    common_gap_at_this_scale = (
        materials["mass"].square() + reference_speed_sq * k.square()
    )
    common_limit = reference_gap.square() + reference_speed_sq * k.square()
    common_residual = omega.square() - common_limit
    drift, duration = common_drift(
        materials, reference_time, float(acq.BASE_MU), materials["v0"], k
    )
    # The term below bounds the lattice piece alone. The drift estimate already
    # includes the complete difference of material and critical coefficients.
    z0 = sin(materials["d"].hi / 2) ** 2
    v = materials["v"].hi
    zmax = z0 + v * sin(q.hi / 2) ** 2
    quartic = (
        q.hi**4
        * materials["scale"] ** 2
        / materials["time"].lo ** 2
        * (v / (12 * (1 - z0)) + v**2 / (8 * (1 - zmax) ** 2))
    )
    end = boundary_read(q, bench, materials, n)
    return {
        "macro_k": k.bounds(),
        "macro_frequency": omega.bounds(),
        "physical_phase": record["phase"].bounds(),
        "raw_ordinary_q": q.bounds(),
        "two_separate_spatial_q": record["separate_q"],
        "finite_ordering_forecast": own.bounds(),
        "fits_exact_finite_relation": omega.intersects(own),
        "parabolic_tangent": tangent.bounds(),
        "rejects_parabolic_tangent": not omega.intersects(tangent),
        "linear_detuning_squared_frequency_residual": residual.bounds(),
        "strictly_negative_second_order_enclosure": allowance.bounds(),
        "fits_second_order_enclosure": residual.intersects(allowance),
        "directly_resolved_negative_residue": residual.hi < 0,
        "rejects_critical_speed_at_independently_measured_current_gap": not omega.square().intersects(
            common_gap_at_this_scale
        ),
        "rejects_exact_limit_at_selected_macro_k": not omega.square().intersects(
            common_limit
        ),
        "fits_finite_approach_to_common_limit": common_residual.intersects(
            Span(-drift - quartic, drift + quartic)
        ),
        "squared_error_common_limit_allowance": drift + quartic,
        "clock_drift_upper": duration,
        "boundary": dict(
            end,
            naive_dirichlet_excluded_in_wavelength=end["q_dirichlet_minus_fringe"][0]
            > 0,
            naive_dirichlet_excluded_in_frequency=not omega.intersects(
                Span(*end["dirichlet_prediction"])
            ),
        ),
    }
