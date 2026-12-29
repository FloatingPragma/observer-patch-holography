"""Recover exponential expansion in caller units from three echoes and forecast a fourth."""

from math import exp, expm1, isclose, isfinite, log, pi, sqrt


def forecast(spacing, returns, first_delay):
    """Return H, total fixed wait and the next gap (None if beyond the horizon)."""
    if len(returns) != 3:
        raise ValueError("Three returns required")
    p, q = returns[1] - returns[0], returns[2] - returns[1]
    if not (0 < spacing < p < q and first_delay > 0):
        raise ValueError(
            "A nonzero comoving path on the expanding branch requires s < p < q"
        )

    def ratio(h):
        return exp(-h * (p - spacing)) * expm1(-h * q) / expm1(-h * p)

    lo, hi = 0.0, 1.0 / spacing
    while ratio(hi) > 1:
        hi *= 2
    for _ in range(90):
        mid = (lo + hi) / 2
        if ratio(mid) > 1:
            lo = mid
        else:
            hi = mid
    h = (lo + hi) / 2
    coefficient = expm1(-h * p) / expm1(-h * spacing)
    wait = first_delay - log(coefficient) / h
    if wait < -1e-11 * max(1.0, first_delay):
        raise ValueError("Receipts imply a negative handling time")
    log_removed = h * (q - spacing) + log(-expm1(-h * q))
    next_gap = None if log_removed >= 0 else -log(-expm1(log_removed)) / h
    return h, max(0.0, wait), next_gap


def control():
    # Independent null-leg generator with a proper wait at the mirror.
    tested = finite = 0
    for h in (0.1, log(2), 1.3):
        for spacing in (0.25, 0.5, 1):
            for wait in (0, 0.2, 0.7):
                for comoving_length in (0.01, 0.03, 0.1):

                    def flight(t):
                        remaining = exp(-h * t) - h * comoving_length
                        return -log(remaining) / h if remaining > 0 else float("inf")

                    receives = [flight(flight(i * spacing) + wait) for i in range(4)]
                    if not isfinite(receives[2]):
                        continue
                    found, measured_wait, next_gap = forecast(
                        spacing, receives[:3], receives[0]
                    )
                    assert isclose(found, h, rel_tol=1e-9)
                    assert isclose(measured_wait, wait, abs_tol=2e-10)
                    tested += 1
                    if isfinite(receives[3]):
                        finite += 1
                        assert isclose(
                            next_gap, receives[3] - receives[2], rel_tol=2e-9
                        )
                    else:
                        assert next_gap is None
    assert 0 < finite < tested
    print(
        f"{tested} independent controls: {finite} finite fourth returns, {tested - finite} beyond the ideal horizon."
    )
    # H=ln(2), wait log_2(4/3) and H*chi/c=1/56 give the transformed
    # receptions 23/32, 11/32, 5/32 and 2/32.
    example = [-log(x / 32, 2) for x in (23, 11, 5)]
    found, wait, gap = forecast(1, example, example[0])
    assert isclose(found, log(2)) and isclose(wait, log(4 / 3, 2))
    assert isclose(example[-1] + gap, 4)
    assert not isclose(example[-1] + gap, 4.25)
    area_in_planck_units = 1.631 * 20 * 4**202
    rate = sqrt(4 * pi / area_in_planck_units)
    print(
        "Conditional H per Planck tick",
        rate,
        "maximum drift over 745 ticks at delay <=250:",
        745 * expm1(rate * 250),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    control()
