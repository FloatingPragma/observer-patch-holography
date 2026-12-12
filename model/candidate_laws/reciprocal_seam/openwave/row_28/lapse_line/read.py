"""Infer stationary rates from paired returns and independent hand counts."""

from fractions import Fraction as Q
from itertools import permutations, combinations
import json
import math
from pathlib import Path

from mpmath import mp

from model.cosmology import PIXEL_AREA
from ...row_27.charged_wave_ranging import clock_reader as hand

PORTS = {
    "R": (1597151114, 1597151117),
    "B": (1597151118, 1597151113),
    "A": (1597151106, 1597150785),
    "L": (1597150784, 1597151104),
    "E": (1597150790, 1597150796),
}
SEED = 281212
WAIT = 8
UNIT = 10**8
BANKS = 20 * 3 * hand.CHECKPOINTS * 2
OUT = Path(__file__).with_name("readings.json")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def first(log):
    return next((i for i, (a, b) in enumerate(log) if abs(a - b) > UNIT // 10000), None)


def report(rows):
    """Check signs and local stamps. Both polarities are relative to matched blanks."""
    ends = []
    for wait in (0, WAIT):
        f, g = (rows[name + str(wait)] for name in ("forward", "reverse_charge"))
        for leg in ("call", "reply"):
            n = first(f[leg])
            require(
                n is not None and n > 0 and first(g[leg]) == n, "Missing or moved mark"
            )
            require(n + 1 == len(f[leg]) == len(g[leg]), "Truncated marker")
            for i, ((a, b), (c, d)) in enumerate(zip(f[leg], g[leg], strict=True)):
                require(abs(a - b + c - d) <= 2, "Charge reversal")
                require(i == n or abs(a - b) <= 1, "Premature sign")
        ends.append((first(f["call"]), first(f["reply"])))
    (a, p), (b, t) = ends
    require(a == b and 2 * a == p and t - p == WAIT, "Return changed")
    return a


def time_panel(banks):
    def elapsed(key):
        return hand.elapsed({"moved_and_quarter_turned": banks[key]}, BANKS)

    prompt = elapsed("prompt_home")
    waited = elapsed("waited_home")
    remote = elapsed("remote_wait")
    ratio = hand.divide_positive(hand.subtract(waited, prompt), remote)
    require(prompt[0] > 0 and ratio[0] > 0, "Nonpositive elapsed time")
    return tuple(x / 2 for x in prompt), ratio


def intersect(a, b):
    p, q = max(a[0], b[0]), min(a[1], b[1])
    require(p <= q, "Disjoint readings")
    return p, q


def multiply(a, b):
    return a[0] * b[0], a[1] * b[1]


def infer(pairs, slots="RBALE"):
    """The estimator sees just the three hand logs per direction."""
    gauges = {}
    rays = {}
    for k, panel in pairs.items():
        rays[k], gauges[k] = time_panel(panel)
    unit = (1.0, 1.0)
    scales = {"B": unit}
    for p in slots.replace("B", ""):
        scales[p] = intersect(
            gauges["B" + p], hand.divide_positive(unit, gauges[p + "B"])
        )
    for p, q in permutations(slots, 2):
        intersect(hand.divide_positive(scales[q], scales[p]), gauges[p + q])
    distances = {}
    for p, q in combinations(slots, 2):
        distances[p + q] = intersect(
            multiply(scales[p], rays[p + q]), multiply(scales[q], rays[q + p])
        )
    return scales, distances


def held(f_r, f_a):
    """Equal optical gaps. The central clock has inverse lapse one."""
    c = (f_r + f_a) / 2
    return c, 2 * c * f_a - 1


def angular_certificate():
    """Exact slacks for the outer boxes in the five-port test."""
    low, high, k = Q(99, 100), Q(101, 100), Q(1, 2)
    # Midpoint argument at k = 1/2. cosh x >= 1+x²/2 and exp y <= 1/(1-y).
    rho = Q(1, 5)
    require(high**2 - low**2 == rho**2, "Midpoint allowance")
    gap = 1 + (k * low) ** 2 / 2 - high / (1 - k * rho)
    require(gap > 0 and low * (k * low) / (1 + k * low) > rho, "Rate gap")
    # Then k is smaller. Bound sinh(x)/x above by 1/(1-x²/6).
    deficit = (2 * high - 2 * low) * 2 * high / (low**2 * (1 - (2 * k * high) ** 2 / 6))
    separation = (
        (low**2 - (high - low) ** 2) * (1 - (k * high) ** 2 / 6) ** 2 / (2 * high**2)
    )
    require(deficit < Q(1, 10) and separation > Q(2, 5), "Angle margins")
    return {
        "trial_rate": "1/2",
        "midpoint_conflict": str(gap),
        "upper_one_plus_cos_at_RBA_and_RBE": str(deficit),
        "lower_one_minus_cos_at_ABE": str(separation),
    }


def controls():
    # Exact central geodesic and accelerated flat interpretations on one line.
    f_r, f_a = Q(5, 4), Q(5, 4)
    c, f_l = held(f_r, f_a)
    require(c == f_r and f_l == Q(17, 8) and f_l != 2, "Held clock")
    y = Q(1, 3)

    # exp(k*x) = 2**x, beta = 1/3 supplies an off-centre tilt.
    def f(x):
        return ((1 + y) * Q(2) ** x + (1 - y) * Q(2) ** (-x)) / 2

    require(held(f(-1), f(1)) == (c, f(2)), "Tilted line")
    with mp.workdps(180):
        h = mp.sqrt(4 * mp.pi / (20 * 4**202 * mp.mpf(str(PIXEL_AREA))))
        return {
            "positive_rate_per_gap": "log(2)",
            "geodesic_RBAL": [str(f_r), "1", str(f_a), str(f_l)],
            "same_optical_rate_tilt_one_third": [str(f(i)) for i in (-1, 0, 1, 2)],
            "held_clock_only_residual_if_two": str(Q(2) - f_l),
            "conditional_H_times_Planck_time": mp.nstr(h, 10),
            "central_unit_gap_cosh_minus_one": mp.nstr(2 * mp.sinh(h / 2) ** 2, 10),
        }


def analyze(record):
    require({p: tuple(q) for p, q in record["ports"].items()} == PORTS, "Port identity")
    require(
        record["banks"] == BANKS and record["copies_per_query"] == hand.SHOTS, "Banks"
    )
    pairs = record["pairs"]
    require(set(pairs) == {"".join(k) for k in permutations(PORTS, 2)}, "Pair menu")
    # Blind hand readout does not take trigger numbers or an assumed rate.
    f, d = infer({k: panel["hand"] for k, panel in pairs.items()})
    stamps = {k: report(panel) for k, panel in pairs.items()}
    for k, (lo, hi) in d.items():
        n = stamps[k]
        require(
            n == stamps[k[::-1]] and 0.99 * n < lo <= n <= hi < 1.01 * n, "Range box"
        )
    for lo, hi in f.values():
        require(0.99 < lo <= 1 <= hi < 1.01, "Gain box")
    require(
        [stamps[k] for k in d] == [1, 2, 3, 2, 1, 2, 1, 1, 1, 2], "Station geometry"
    )
    # Equal optical gaps and an exact optical line are extra conditions here.
    z = [held(f["R"][i], f["A"][i]) for i in (0, 1)]
    fl = (z[0][1], z[1][1])
    intersect(fl, f["L"])
    return {
        "stamps": {k: stamps[k] for k in d},
        "ranges_in_B_radians": {k: hand.outward(v) for k, v in d.items()},
        "inverse_lapses": {k: hand.outward(v) for k, v in f.items()},
        "line_only": {
            "cosh_interval": hand.outward((z[0][0], z[1][0])),
            "upper_rate_times_gap": math.ceil(math.acosh(z[1][0]) * 1e8) / 1e8,
            "held_inverse_L": hand.outward(fl),
        },
        "angle_test": angular_certificate(),
        "controls": controls(),
    }


if __name__ == "__main__":
    data = json.loads(OUT.read_bytes())
    result = analyze(data)
    require(result == data["analysis"], "Analysis drift")
    print(json.dumps(result, indent=2))
