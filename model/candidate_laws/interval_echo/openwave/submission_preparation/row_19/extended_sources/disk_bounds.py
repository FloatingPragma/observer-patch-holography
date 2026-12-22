"""Finite rational orbital bounds for every independent inventory-replacement lifetime."""

from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, comb
from pathlib import Path
import runpy

B = runpy.run_path(
    str(Path(__file__).resolve().with_name("proof_bounds.py")),
    run_name="_positive_kernel",
)
UNIT = B["UNIT"]
A = B["A"]
PI_LOW = B["PI_LOW"]
PI_HIGH = B["PI_HIGH"]
CALIBRATOR = "NGC3198"


def dec(x):
    return Q(str(x))


def primitive(z):
    sign = -1 if z < 0 else 1
    t = abs(z)
    return sign * (t**3 / 6 if t <= A else A**2 * t + A**4 / (2 * t) - Q(4, 3) * A**3)


def exposure_without_pi(r, edges, surface):
    """Exact spherical angular and radial integral per annulus, divided by pi."""
    values = [primitive(r + x) + primitive(r - x) for x in edges]
    milli = 0
    for left, right, sigma in zip(values[:-1], values[1:], surface, strict=True):
        piece = 10**9 * sigma * (right - left) / r
        assert piece >= 0
        milli += int(piece)
    return Q(milli, 1000), Q(milli + len(surface), 1000)


@lru_cache(maxsize=1)
def clock_coefficients():
    return [
        (B["UNIT"] - B["upper_power"](3 * UNIT // 4, t), w)
        for t, w in B["clock_weights"]()
    ]


def fixed_lower(q):
    exposure = int(4 * q * UNIT)
    return sum(
        w * B["exp_hit"](exposure * chance // UNIT) // UNIT
        for chance, w in clock_coefficients()
    )


def fresh_upper(q):
    # Evaluate a lower enclosure for exp(-q) by dyadic subdivision and the
    # alternating cubic. Rounding the survival down and the response up
    # preserves the upper speed bound.
    if q > 32:
        return UNIT
    halves = 0
    while q > Q(1, 8):
        q /= 2
        halves += 1
    miss = int(UNIT * (1 - q + q * q / 2 - q**3 / 6))
    for _ in range(halves):
        miss = miss * miss // UNIT
    h = UNIT - miss
    pp = [h**i * UNIT ** (12 - i) for i in range(13)]
    num = sum(comb(23, i) * pp[(i + 1) // 2] for i in range(1, 24, 2))
    den = sum(comb(23, i) * pp[i // 2] for i in range(0, 24, 2))
    return (UNIT * num + den - 1) // den


def galaxy(row, G, step=Q(2, 25)):
    edges = list(map(dec, row["edges"]))
    surface = list(map(dec, row["surface_msun_pc2"]))
    radii = list(map(dec, row["radius_kpc"]))
    vobs = list(map(dec, row["observed_kms"]))
    errors = list(map(dec, row["error_kms"]))
    baryons = list(map(dec, row["baryons_kms"]))
    # The reported ordinary force template is already included in SPARC v_b.
    mass_lo = 0
    mass_hi = 0
    start = Q()
    under = []
    over = []
    bounds = []
    gains = []
    for r, obs, error, vb in zip(radii, vobs, errors, baryons, strict=True):
        pieces = ceil((r - start) / step)
        width = (r - start) / pieces
        factor = (1 + width / (2 * A)) ** 4
        for j in range(pieces):
            lo = start + j * width
            hi = lo + width
            m_low, m_high = exposure_without_pi((lo + hi) / 2, edges, surface)
            q_low = PI_LOW * m_low / (4 * 14215000 * factor)
            q_high = PI_HIGH * m_high * factor / (4 * 14214000)
            vol = (hi**3 - lo**3) * Q(4, 3)
            mass_lo += int(16050000 * PI_LOW * vol * fixed_lower(q_low) / UNIT)
            mass_hi += ceil(16052000 * PI_HIGH * vol * fresh_upper(q_high) / UNIT)
        speed_low = vb * vb + G * mass_lo / r
        speed_high = vb * vb + G * mass_hi / r
        low_required = max(0, max(0, obs - 2 * error) ** 2 - vb * vb) * r
        high_allowed = ((obs + 2 * error) ** 2 - vb * vb) * r
        if high_allowed < 0 or (mass_hi == 0 and low_required > 0):
            gains.append(None)
        else:
            gains.append(
                (
                    low_required / (G * mass_hi) if mass_hi else Q(0),
                    high_allowed / (G * mass_lo) if mass_lo else None,
                )
            )
        if speed_high < max(0, obs - 2 * error) ** 2:
            under.append(float(r))
        if speed_low > (obs + 2 * error) ** 2:
            over.append(float(r))
        bounds.append([int(speed_low * 1000), ceil(speed_high * 1000)])
        start = r
    return dict(
        any_lifetime_below_2errors_kpc=under,
        any_lifetime_above_2errors_kpc=over,
        speed_squared_interval_in_1e3_kms_squared=bounds,
    ), gains


def angular_aperture_control():
    """Two opposite receivers at the same radius in the single-appointment sky kernel.

    Source strength is in log(2) units. A Poisson exponent m log(2) has
    the same quiet probability as m fair zero bits. Each receiver counts
    the complete 256-word bank. The source arrangements have equal mass.
    """
    kernel = ((Q(1, 4), Q(1, 16)), (Q(1, 16), Q(1, 4)))
    result = {}
    for name, source in (("one_direction", (32, 0)), ("spread", (16, 16))):
        counts = []
        for weights in kernel:
            exponent = sum(q * n for q, n in zip(weights, source, strict=True))
            assert exponent.denominator == 1 and 0 <= exponent <= 8
            mask = (1 << int(exponent)) - 1
            counts.append(sum(bool(word & mask) for word in range(256)))
        result[name] = counts
    localized, spread = result["one_direction"], result["spread"]
    assert localized[0] > spread[0] and sum(localized) < sum(spread)
    return dict(trials_per_receiver=256, paid=result)


def certify(maps, fit):
    assert 14214000 <= fit["emitter_mass_msun"] <= 14215000
    assert 16050000 <= fit["density_coefficient"] <= 16052000
    table = {}
    gains = []
    for g, row in maps["maps"].items():
        table[g], allowed = galaxy(row, dec(maps["G"]))
        if g != CALIBRATOR:
            gains.extend(
                (g, r, p)
                for r, p in zip(row["radius_kpc"], allowed, strict=True)
                if p is not None
            )
    keys = ("any_lifetime_below_2errors_kpc", "any_lifetime_above_2errors_kpc")
    counts = [
        sum(len(row[k]) for g, row in table.items() if g != CALIBRATOR) for k in keys
    ]
    possible = [p for _, _, p in gains if p[1] is None or p[0] <= p[1]]
    # A maximum of a finite collection of closed intervals occurs at a lower endpoint.
    best, k = max(
        (sum(low <= x and (h is None or x <= h) for low, h in possible), x)
        for x in {p[0] for p in possible}
    )
    resolved = {
        (g, r)
        for g, row in maps["maps"].items()
        if g != CALIBRATOR
        for r in row["radius_kpc"]
        if 1.6 <= r <= row["edges"][-1]
    }
    light = [(p[0], g, r) for g, r, p in gains if (g, r) in resolved and p[0] > 0]
    heavy = [
        (p[1], g, r)
        for g, r, p in gains
        if (g, r) in resolved and p[0] > 0 and p[1] is not None
    ]
    low, lower_g, lower_r = max(light)
    high, upper_g, upper_r = min(heavy)
    assert high < low and lower_g != upper_g
    return dict(
        galaxies=table,
        fixed_radial_inventory_angular_control=angular_aperture_control(),
        held_below=counts[0],
        held_above=counts[1],
        mapped_above_two_receiver_radii=dict(
            rings=len(resolved),
            below=sum(r in table[g][keys[0]] for g, r in resolved),
            above=sum(r in table[g][keys[1]] for g, r in resolved),
        ),
        free_common_amplitude=dict(
            maximum_potentially_compatible=best,
            maximizing_example=float(k),
            lower_witness=[lower_g, lower_r, float(low)],
            upper_witness=[upper_g, upper_r, float(high)],
        ),
        held_rings=sum(
            len(v["radius_kpc"]) for g, v in maps["maps"].items() if g != CALIBRATOR
        ),
    )
