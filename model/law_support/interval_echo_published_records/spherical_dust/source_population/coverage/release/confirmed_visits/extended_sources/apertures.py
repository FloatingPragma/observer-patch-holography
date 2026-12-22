"""Observable aperture bounds using the published XMM shell readings and lens radii."""

from functools import lru_cache
from hashlib import sha256
from math import asin, atanh, ceil, cos, expm1, log1p, pi, radians, sin, sqrt, tanh
from pathlib import Path
import struct

HERE = Path(__file__).resolve().parent
A = 0.8
ALPHA = 0.25
L = 23
KPC_M = 3.0856775814913673e19
UNIT_M3 = 1.14 * 1.67262192369e-27 * 1e6 * KPC_M**3 / 1.98847e30


def gas_bins(name, row, base=HERE):
    data = (base / "data" / (name + "_density_L1.fits")).read_bytes()
    assert sha256(data).hexdigest() == row["density_sha256"]

    def header(offset):
        head = {}
        while offset + 80 <= len(data):
            card = data[offset : offset + 80].decode("ascii")
            offset += 80
            if card.startswith("END "):
                return head, (offset + 2879) // 2880 * 2880
            if card[8:10] == "= ":
                key = card[:8].strip()
                head[key] = card[10:].split("/", 1)[0].strip().strip("'").strip()
        raise ValueError("FITS header lacks END")

    primary, offset = header(0)
    h, start = header(offset)
    assert (
        primary["NAXIS"] == "0" and h["XTENSION"] == "BINTABLE" and h["NAXIS1"] == "20"
    )
    assert [h["TTYPE" + str(i)] for i in range(1, 6)] == [
        "R_IN",
        "R_OUT",
        "NE",
        "NE_LOW",
        "NE_HIGH",
    ]
    assert [h["TFORM" + str(i)] for i in range(1, 6)] == ["E"] * 5
    assert [h["TUNIT" + str(i)] for i in range(1, 6)] == ["kpc"] * 2 + ["cm-3"] * 3
    assert h["CLUSTER"].upper() == name
    n = int(h["NAXIS2"])
    values = list(struct.iter_unpack(">5f", data[start : start + 20 * n]))
    assert all(
        0 <= inner < h and 0 <= low <= ne <= high for inner, h, ne, low, high in values
    )
    assert all(abs(x[1] - y[0]) < 0.02 for x, y in zip(values, values[1:]))
    return values, [float(h[k]) for k in ("RA", "DEC")]


def offset_kpc(z, c1, c2):
    d = (
        sin(radians(c1[1] - c2[1]) / 2) ** 2
        + cos(radians(c1[1]))
        * cos(radians(c2[1]))
        * sin(radians(c1[0] - c2[0]) / 2) ** 2
    )
    angle = 2 * asin(sqrt(d))
    # Simpson integration of the lens observers' published flat distance chart.
    n = 128
    integral = (z / n / 3) * sum(
        (1 if i in (0, n) else 4 if i % 2 else 2)
        / sqrt(0.3 * (1 + z * i / n) ** 3 + 0.7)
        for i in range(n + 1)
    )
    return angle * 299792.458 * 1000 / 70 * integral / (1 + z)


def fresh(q):
    if q <= 0:
        return 0.0
    h = sqrt(-expm1(-q))
    return h * tanh(L * atanh(h)) if h < 1 else 1.0


def bulk(b):
    return 4 * pi * A**3 * (4 / 3 - A / b)


@lru_cache(maxsize=1)
def time_bins():
    # Exact integer first-return multiplicities. Discard the surviving tail.
    counts = [1] + [0] * (L - 1)
    old = 0
    start = 1
    bins = []
    for t in range(1, 3073):
        counts = [
            counts[i - 1] + 2 * k + counts[(i + 1) % L] for i, k in enumerate(counts)
        ]
        old = 4 * old + counts[0]
        counts[0] = 0
        if t >= start + start // 64 or t == 3072:
            bins.append((start, old / (1 << (2 * t))))
            start = t + 1
            old = 0
    return bins


@lru_cache(maxsize=None)
def fixed_volumes(b, history):
    n = max(128, ceil(log1p((b - A) / A) / 0.005))
    heights = [A * (b / A) ** (k / n) for k in range(n + 1)]
    mass = [4 * pi * A**3 / 3] + [
        4 * pi * (h**3 - inner**3) / 3 for inner, h in zip(heights, heights[1:])
    ]
    rates = [ALPHA] + [ALPHA * (A / h) ** 4 for h in heights[1:]]

    def exponent(t, p):
        if history == "fixed":
            return -expm1(t * log1p(-p))
        if history != "renewed":
            raise ValueError(history)
        s = 0.75
        u = 1 - s + s * p
        return p * (1 - s) * t / u + s * p * p / u**2 * (
            -expm1(t * (log1p(s - 1) + log1p(-p)))
        )

    return [
        (w, sum(v * exponent(t, p) for v, p in zip(mass, rates, strict=True)))
        for t, w in time_bins()
    ]


def one_group(b, moment, m0, history):
    if history == "fresh":
        return fresh(ALPHA * bulk(b) * moment / m0)
    if history not in ("fixed", "renewed"):
        raise ValueError(history)
    return sum(w * (-expm1(-v * moment / m0)) for w, v in fixed_volumes(b, history))


def disc_certificate(
    bins,
    radius,
    offset,
    gas_lower,
    cut,
    *,
    background_radius,
    efficiency,
    clump,
    m0,
    density,
    history,
):
    """Use concavity of storage under spatial averaging on protected emitting shells."""
    if background_radius < radius:
        raise ValueError(
            "The background allowance must cover the largest admitted aperture."
        )
    conservative = max(0.0, radius - offset)
    normal = sum(
        (4 * pi / 3) * (h**3 - inner**3) * g
        for (inner, h, *_), g in zip(bins, gas_lower, strict=True)
        if h <= conservative
    ) / sqrt(clump)
    # For the normalized truncated kernel k, concavity gives F(k*u) >= k*F(u).
    # Every contributing shell is wholly inside the aperture after spreading by b.
    # The moment bound applies separately to its measured RMS and does not need
    # homogeneity or separation between neighboring sources.
    best = (0.0, 2.0, 0)
    for b in (2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 160.0):
        kept = [
            ((4 * pi / 3) * (hi**3 - lo**3), g)
            for (lo, hi, *_), g in zip(bins, gas_lower, strict=True)
            if hi + b <= conservative and g > 0
        ]
        mass = density * sum(
            volume / clump * one_group(b, efficiency * g * sqrt(clump), m0, history)
            for volume, g in kept
        )
        if mass > best[0]:
            best = mass, b, len(kept)
    background = 4 * pi / 3 * background_radius**3 * cut
    return dict(
        additional_msun=best[0],
        gas_msun=normal,
        background_allowance_msun=background,
        total_lower_msun=max(0.0, best[0] + normal - background),
        kernel_extent_kpc=best[1],
        protected_shells=best[2],
    )


def threshold(fn, low, high):
    if fn(low) > 0:
        return low
    if fn(high) <= 0:
        return high
    for _ in range(37):
        mid = (low + high) / 2
        if fn(mid) > 0:
            high = mid
        else:
            low = mid
    return high


def cluster_bounds(data, fit, base=HERE):
    m0 = fit["emitter_mass_msun"]
    density = fit["density_coefficient"]
    out = {}
    for name, row in data["clusters"].items():
        bins, centre = gas_bins(name, row, base)
        sep = offset_kpc(row["redshift"], centre, [row["ra_deg"], row["dec_deg"]])
        R, rlo, rhi = row["radius_mpc"]
        M, _, mhi = row["aperture_mass_1e14_msun"]
        cases = {}
        for tag, s, gas_scale, lens_scale, margin, bg in (
            ("nominal", 0, 1, 1, 0, 0),
            ("two_errors", 2, 1, 1, 0, 0),
            ("widened", 2, 0.8, 1.10, 50, 1000),
        ):
            radius = (R - s * rlo) * 1000
            upper_radius = (R + s * rhi) * 1000
            limit = (M + s * mhi) * lens_scale * 1e14
            lower = [
                UNIT_M3 * gas_scale * max(0, ne - s * (ne - low))
                for _, _, ne, low, _ in bins
            ]

            def cert(e, c, h):
                return disc_certificate(
                    bins,
                    radius,
                    sep + margin,
                    lower,
                    bg,
                    background_radius=upper_radius,
                    efficiency=e,
                    clump=c,
                    m0=m0,
                    density=density,
                    history=h,
                )

            branches = {}
            for history in ("fresh", "renewed", "fixed"):
                ordinary = cert(1, 1, history)
                ratio = ordinary["total_lower_msun"] / limit
                eff = threshold(
                    lambda e: cert(e, 1, history)["total_lower_msun"] / limit - 1, 0, 1
                )
                invc = threshold(
                    lambda u: cert(1, 1 / u, history)["total_lower_msun"] / limit - 1,
                    1e-4,
                    1.0,
                )
                branches[history] = dict(
                    **ordinary,
                    ratio_to_lens_upper=ratio,
                    maximum_uniform_hot_efficiency=eff,
                    minimum_clumping=1 / invc,
                    ratio_with_clumping_169=cert(1, 1.69, history)["total_lower_msun"]
                    / limit,
                )
            cases[tag] = dict(
                radius_lower_kpc=radius,
                radius_upper_kpc=upper_radius,
                lens_mass_upper_msun=limit,
                **branches,
            )
        out[name] = dict(
            centre_separation_kpc=sep, measured_shells=len(bins), cases=cases
        )
    return out
