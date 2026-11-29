"""Can any positive common emitter and gravity conversion satisfy an orbit and a cluster?"""

from fractions import Fraction as Q
from functools import lru_cache
from math import ceil
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
geo = runpy.run_path(str(HERE / "upper_bound.py"), run_name="_direction_certificate")
raw = geo["raw"]
A = geo["A"]
PI = geo["PI"]
L = geo["L"]
MREF = 14214000
RHO = 16051000


def required(row, R):
    i = row["radius_kpc"].index(float(R))
    v, e, b = [Q(str(row[k][i])) for k in ("observed_kms", "error_kms", "baryons_kms")]
    return max(0, v - 2 * e) ** 2 - b * b


def paired_dilute(row, R, G):
    """Point clouds provide a linear field. A positive bound on lost outward mass adds a quadratic error."""
    edges = geo["to_rational"](row["edges"])
    surface = geo["to_rational"](row["surface_msun_pc2"])
    S = edges[-1]
    assert R - S >= 3 * A / 2
    M = [
        PI * 10**6 * density * (outer**2 - inner**2)
        for density, inner, outer in zip(surface, edges[:-1], edges[1:], strict=True)
    ]
    norm = 16 * PI * A**3 * Q(L, 12)

    def radial(d):
        return (1 - 3 * A / (4 * d)) / d**2

    lin = (
        G
        * R
        * RHO
        * norm
        * sum(
            m * (radial(R - r) + radial(R + r)) / 2
            for m, r in zip(M, edges[1:], strict=True)
        )
        / MREF
    )
    second = Q(L * (2 * L**2 + 1), 3)
    loss = (
        G
        * R
        * RHO
        * second
        / 2
        * (sum(M) * A**4 / (4 * MREF)) ** 2
        / (1 - S / R) ** 8
        * (5 * PI**2)
        / (32 * R**7)
    )
    # Even at infinitesimal emitter intensity one persistent emitter can be
    # visited twice. For T appointments the loss from T*h is bounded by
    # choose(T, 2)*h², before accounting for coincidences of different emitters.
    # Both losses use the same outward-hemisphere integral; only one contains
    # the square of the total emitter inventory.
    same_emitter_loss = loss * (second - L) / second * MREF / sum(M)
    return lin + same_emitter_loss, loss


def uniform_pair(R, S, G):
    """Uniform intensity-independent upper bound, using opposite-orbit tidal cancellation outside H."""
    best = None
    for H in (3, 4, 5, 6, 8, 10):
        h = H * max(S, R, A)
        x = S / h
        coeff = 8 * (1 + x * x) / (1 - x) ** 4
        local = 4 * PI * R * (R / 3 + (h - R) / 2)
        far = 8 * PI * R**2 / (1 - R / h) ** 3 * (coeff * x + L * A**4 / (16 * h**4))
        value = G * RHO * (local + far)
        if best is None or value < best[0]:
            best = (value, h)
    return best


def cluster_meter(data, base, name="A2142"):
    row = data["clusters"][name]
    fits, centre = raw["fits_rows"](
        base / "data" / (name + "_density_L1.fits"), row["density_sha256"]
    )
    protected, outer, limit, _ = raw["widen"](row, centre)

    @lru_cache(maxsize=None)
    def bound(x, root=Q(13, 10), history="renewed", s=Q(19, 25)):
        gas, stored, bg, extent = raw["component_bounds"](
            fits, protected, outer, root, history, Q(MREF) / x, RHO, retention=s
        )
        assert stored > 0
        return (limit - gas + bg) / stored

    return bound


def encode(q):
    return [q.numerator, q.denominator]


def scale_exclusion(maps, cluster):
    """Certify the two infinite ends and every intervening interval on the truncated photometric maps."""
    G = Q(str(maps["G"]))
    inner = maps["maps"]["NGC2841"]
    dwarf = maps["maps"]["DDO154"]
    a = Q(447, 100)
    r = Q(543, 100)
    r2 = Q(6364, 100)
    lin, quad = paired_dilute(dwarf, r, G)
    need = required(dwarf, r)
    uniform, H = uniform_pair(a, Q(str(inner["edges"][-1])), G)
    uniform_lower = required(inner, a) / uniform
    geometry = geo["exposure_cells"](inner, Q(7, 100))

    @lru_cache(maxsize=None)
    def galaxy(x):
        b, t = geo["cells"](inner, Q(MREF) / x, Q(7, 100), geometry)
        options = {
            "DDO154_5.43": need / (x * (lin + x * quad)),
            "NGC2841_4.47_all_intensities": uniform_lower,
        }
        for R in (a, r2):
            f = 4 * PI * G * R * RHO * geo["force_integral"](R, b, t)
            options[f"NGC2841_{float(R)}"] = required(inner, R) / f
        return max(options.items(), key=lambda z: z[1])

    low = Q(1, 16)
    high = Q(64)
    low_g = need / (lin + low * quad)
    low_c = low * cluster(low)
    high_g = uniform_lower
    high_c = cluster(high)
    assert low_g > low_c and high_g > high_c
    intervals = []

    def cover(lo, hi, depth):
        gname, bottom = galaxy(hi)
        top = cluster(lo)
        if bottom <= top:
            assert depth < 10, (lo, hi, gname, float(bottom), float(top))
            mid = (lo + hi) / 2
            cover(lo, mid, depth + 1)
            cover(mid, hi, depth + 1)
        else:
            intervals.append(
                dict(
                    lambda_min=encode(lo),
                    lambda_max=encode(hi),
                    orbit=gname,
                    gamma_min_floor_1e8=int(bottom * 10**8),
                    gamma_max_ceil_1e8=ceil(top * 10**8),
                    separation_lower_1e6=int(10**6 * bottom / top),
                )
            )

    lo = low
    while lo < high:
        hi = min(high, 2 * lo)
        cover(lo, hi, 0)
        lo = hi
    assert all(v["gamma_min_floor_1e8"] > v["gamma_max_ceil_1e8"] for v in intervals)
    assert all(
        p["lambda_max"] == q["lambda_min"] for p, q in zip(intervals, intervals[1:])
    )
    return dict(
        reference_mass_msun=MREF,
        reference_density_msun_kpc3=RHO,
        lower_end=dict(
            lambda_max=encode(low),
            min_product_floor_1e8=int(low_g * 10**8),
            max_product_ceil_1e8=ceil(low_c * 10**8),
        ),
        middle=intervals,
        upper_end=dict(
            lambda_min=encode(high),
            min_gain_floor_1e8=int(high_g * 10**8),
            max_gain_ceil_1e8=ceil(high_c * 10**8),
            outer_tidal_boundary_kpc=float(H),
        ),
        conservative_cluster_retention_upper=[19, 25],
    )
