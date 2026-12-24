"""Integer lower enclosures of the five widened cluster apertures, including clock tails."""

from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import ceil, isqrt
import struct

UNIT = 10**13
MICRO = 10**6
A = Q(4, 5)
PI_LOW, PI_HIGH = Q(314159265, 10**8), Q(314159266, 10**8)
GAS_CONVERSION_LOW = 28173000
M0_HIGH = 14215000
RHO_LOW = 16050000


def fixed(x):
    return int(x * UNIT)


def exp_hit(z):
    """1-exp(-z) bounded from below using eight positive Taylor terms for exp(z)."""
    term = total = UNIT
    for j in range(1, 9):
        term = term * z // (UNIT * j)
        total += term
    return UNIT - (UNIT**2 + total - 1) // total


def upper_power(p, n):
    value = UNIT
    while n:
        if n & 1:
            value = (value * p + UNIT - 1) // UNIT
        p = (p * p + UNIT - 1) // UNIT
        n //= 2
    return value


@lru_cache(maxsize=1)
def clock_weights():
    # Probabilities use denominator 4^t. Dropping the tail and rounding every
    # positive probability down preserves the direction of the final inequality.
    state = [0] * 23
    state[0] = 1
    rows = []
    start = 1
    acc = 0
    for t in range(1, 1537):
        state = [
            state[(i - 1) % 23] + 2 * state[i] + state[(i + 1) % 23] for i in range(23)
        ]
        acc = 4 * acc + state[0]
        state[0] = 0
        if t == start + start // 24 or t == 1536:
            rows.append((start, (acc * UNIT) // (4**t)))
            start = t + 1
            acc = 0
    assert sum(p for _, p in rows) <= UNIT
    return rows


@lru_cache(maxsize=None)
def volumes(extent, history, retention=Q(3, 4)):
    if history == "fresh":
        v = PI_LOW * A**3 * (Q(4, 3) - A / extent)
        return [(p, fixed(t * v)) for t, p in clock_weights()]
    stop = int(extent * MICRO)
    left = int(A * MICRO)
    pieces = [(fixed(4 * PI_LOW * A**3 / 3), UNIT // 4)]
    while left < stop:
        right = min(stop, left + max(1, left // 100))
        shell = fixed(4 * PI_LOW * Q(right**3 - left**3, 3 * MICRO**3))
        rate = fixed((A * MICRO / right) ** 4 / 4)
        pieces.append((shell, rate))
        left = right
    if history == "fixed":
        return [
            (
                weight,
                sum(
                    volume * (UNIT - upper_power(UNIT - rate, t)) // UNIT
                    for volume, rate in pieces
                ),
            )
            for t, weight in clock_weights()
        ]
    if history != "renewed":
        raise ValueError(history)
    terms = []
    s = retention
    assert 0 < s < 1
    for volume, rate in pieces:
        a = Q(rate, UNIT)
        u = 1 - s + s * a
        terms.append(
            (
                volume,
                fixed(a * (1 - s) / u),
                fixed(s * a * a / u**2),
                ceil(UNIT * (1 - u)),
            )
        )
    return [
        (
            weight,
            sum(
                volume
                * (slope * t + offset * (UNIT - upper_power(miss, t)) // UNIT)
                // UNIT
                for volume, slope, offset, miss in terms
            ),
        )
        for t, weight in clock_weights()
    ]


def fits_rows(path, expected):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == expected
    offset = 0
    headers = []
    for _ in range(2):
        fields = {}
        while True:
            entry = raw[offset : offset + 80].decode("ascii")
            offset += 80
            if entry[:8].strip() == "END":
                break
            if entry[8:10] == "= ":
                fields[entry[:8].strip()] = (
                    entry[10:].split("/", 1)[0].strip().strip("'").strip()
                )
        headers.append(fields)
        offset = ((offset + 2879) // 2880) * 2880
    h = headers[1]
    assert h["XTENSION"] == "BINTABLE" and int(h["NAXIS1"]) == 20
    assert [h["TTYPE" + str(i)] for i in range(1, 6)] == [
        "R_IN",
        "R_OUT",
        "NE",
        "NE_LOW",
        "NE_HIGH",
    ]
    rows = [
        tuple(map(Q, struct.unpack_from(">5f", raw, offset + 20 * i)))
        for i in range(int(h["NAXIS2"]))
    ]
    return rows, (Q(h["RA"]), Q(h["DEC"]))


def dec(x):
    return Q(str(x))


def widen(row, centre):
    radius, down, up = map(dec, row["radius_mpc"])
    mass, _, sigma = map(dec, row["aperture_mass_1e14_msun"])
    z = dec(row["redshift"])
    # The path linear in latitude and longitude has length at most its flat
    # length in degrees. H(z)>=H0 gives an independent distance upper bound.
    ra = centre[0] - dec(row["ra_deg"])
    lat = centre[1] - dec(row["dec_deg"])
    sq = (ra**2 + lat**2) * ((PI_HIGH / 180) * Q(299792458, 70) * z / (1 + z)) ** 2
    sep = isqrt(sq.numerator // sq.denominator) + 1
    return (
        (radius - 2 * down) * 1000 - 50 - sep,
        (radius + 2 * up) * 1000,
        (mass + 2 * sigma) * Q(11, 10) * 10**14,
        sep,
    )


def component_bounds(
    rows,
    protected,
    background_radius,
    root_clump,
    history,
    m0_high=M0_HIGH,
    rho_low=RHO_LOW,
    retention=Q(3, 4),
):
    """Lower ordinary gas and stored mass, and an upper subtracted background."""
    c = root_clump**2
    shells = []
    for a, b, ne, low, _ in rows:
        vol = Q(4, 3) * PI_LOW * (b**3 - a**3)
        g = GAS_CONVERSION_LOW * Q(4, 5) * max(Q(0), 2 * low - ne)
        shells.append((b, vol, g))
    gas = sum(v * g / root_clump for hi, v, g in shells if hi <= protected)
    background = Q(4000, 3) * PI_HIGH * background_radius**3
    best = (0, 0)
    for b in (2, 5, 10, 20, 40, 80, 160):
        entries = volumes(b, history, retention)
        summed = 0
        for hi, vol, g in shells:
            if hi + b > protected or not g:
                continue
            concentration = fixed(g * root_clump / m0_high)
            prob = sum(
                w * exp_hit(v * concentration // UNIT) // UNIT for w, v in entries
            )
            summed += int(rho_low * vol / c * Q(prob, UNIT))
        best = max(best, (summed, b))
    return int(gas), best[0], ceil(background), best[1]


def one(rows, protected, background_radius, limit, root_clump, history):
    gas, stored, background, extent = component_bounds(
        rows, protected, background_radius, root_clump, history
    )
    low = max(0, gas + stored - background)
    return dict(
        enclosed_lower_msun=low,
        lens_upper_msun=int(limit),
        kernel_extent_kpc=extent,
        ratio_lower_1e4=int(10000 * low / limit),
    )


def certify(data, base):
    result = {}
    for name, row in data["clusters"].items():
        rows, centre = fits_rows(
            base / "data" / (name + "_density_L1.fits"), row["density_sha256"]
        )
        protected, largest, limit, sep = widen(row, centre)
        result[name] = dict(
            centre_distance_upper_kpc=sep,
            cases={
                history + key: one(rows, protected, largest, limit, root, history)
                for history in ("fresh", "renewed", "fixed")
                for key, root in (("_smooth", Q(1)), ("_clumping169", Q(13, 10)))
            },
        )
    return result
