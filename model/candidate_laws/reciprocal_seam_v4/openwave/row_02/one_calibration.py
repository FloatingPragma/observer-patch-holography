"""Transfer two Level 1 home probabilities to both charged paths without refitting."""

from hashlib import sha256
from itertools import product
import json
from math import asin, acos, atan, hypot, pi, sin, sqrt, tan
from pathlib import Path

from ...research.free_records.box import cli
from ...runner import check
from . import guide, staggered
from .alias_transfer import intervals, invert

EPS = 1e-11
ROOT = Path(__file__).parent


def calibration(pair):
    """Use only the two binary launch records at f=-1."""
    (a, b), (y, z) = map(guide.bounds, pair)
    p, q = 1 - sqrt(b), 1 - sqrt(a)
    line = [2 * t * (1 - t) for t in (p, q)]
    if p <= 0.5 <= q:
        line.append(0.5)
    low, h = min(line), max(line)
    values = [
        v / w
        for v, w in product(
            (a * a + low * low - z, b * b + h * h - y), (2 * a * low, 2 * b * h)
        )
    ]
    if min(values) <= -1 or max(values) >= 1:
        raise ValueError("Unresolved folded angle")
    beta = [acos(max(values)) / 2 - EPS, acos(min(values)) / 2 + EPS]
    p, q = p - EPS, q + EPS
    # Both settings have w <= pi/2, and the magnitude of d triples.
    alpha = asin(sqrt(p))
    d = (2 / 3) * sqrt((pi / 2) ** 2 - alpha**2)
    ratio = d * sin(alpha) / (2 * sqrt(1 - q) * alpha)
    if ratio >= 1 or 2 * (d + asin(ratio)) >= pi - beta[1] - EPS:
        raise ValueError("Unresolved whole-turn or reflection ambiguity")
    g, slope = intervals((p, q), beta)
    return dict(
        crossing=[p, q],
        folded=beta,
        angle_upper=2 * (d + asin(ratio)) + EPS,
        first_alias_lower=pi - beta[1],
        exchange=list(g),
        absolute_chi=[v / 3 for v in slope],
    )


def local(g, d):
    w = hypot(g, d / 2)
    theta = atan(d * tan(w) / (2 * w))
    return (g * sin(w) / w) ** 2, 2 * (d + theta)


def parameters(fit, f):
    g0, g1 = fit["exchange"]
    d0, d1 = [(6 * f + 9) * v for v in fit["absolute_chi"]]
    if not (0 < g0 <= g1 and 0 < d0 <= d1 and hypot(g1, d1 / 2) < pi / 2):
        raise ValueError("Outside the short contact branch")
    # sinc decreases and tan(w)/w increases on this branch.
    p = [local(g0, d1)[0] - EPS, local(g1, d0)[0] + EPS]
    beta = [local(g0, d0)[1] - EPS, local(g1, d1)[1] + EPS]
    return p, beta, [d0, d1]


def interval(x, error):
    return [max(0.0, x - error - EPS), min(1.0, x + error + EPS)]


def predict(fit, f):
    crossing, beta, d = parameters(fit, f)
    p, q = crossing
    da = asin(sqrt(q)) - asin(sqrt(p))
    u = (p + q) / 2
    b = sum(beta) / 2
    local_rates = staggered.return_curve(u, b)

    def guide_rates(ncounts):
        tilt = ncounts * sum(d) / 2
        span = ncounts * (d[1] - d[0])
        native = guide.alternate(u, tilt, guide.EARLY)
        return [
            interval(r, n * da + n * (n - 1) * span / 2)
            for n, r in zip(guide.EARLY, native, strict=True)
        ]

    return dict(
        crossing=crossing,
        beta=beta,
        slope=d,
        local=[
            interval(r, n * (da + (beta[1] - beta[0]) / 2))
            for n, r in enumerate(local_rates, 1)
        ],
        guide=guide_rates(7),
        missing_wait=guide_rates(6),
        compensated_inertia=[guide.inertia(1 - 2 * t) for t in (q, p)],
    )


def delivery(fit):
    # A held reference at 0. The extra field after delivery is q²χ.
    low, high = fit["exchange"]
    c, e = fit["absolute_chi"]
    g = (low + high) / 2
    rows = []
    for n in (1, 2):
        rates = []
        for charge in (1, 1, 1, 0, -3):
            w = hypot(g, charge**2 * (c + e) / 4)
            radius = n * ((high - low) / 2 + charge**2 * (e - c) / 4)
            rates.append(interval((g * sin(n * w) / w) ** 2, radius))
        rows.append(rates)
    return rows


def match(observed, expected):
    if len(observed) != len(expected):
        raise ValueError("Missing comparison")
    return [
        max(lo, a) <= min(hi, b)
        for (lo, hi), (a, b) in zip(observed, expected, strict=True)
    ]


def read(mounted=False):
    raw = [(ROOT / (key + ".json")).read_bytes() for key in ("staggered", "guide")]
    one, two = [json.loads(x) for x in raw]
    if mounted:
        for m, record in [(staggered, one), (guide, two)]:
            check(m.read(True), record)
    assert one["stops"] == list(range(1, 13)) and two["native_stops"] == list(
        guide.EARLY
    )
    assert one["local_counts_per_sweep"] == 6 and two["counts_per_sweep"] == 7
    assert one["trials"] == two["trials"] == guide.TRIALS
    gauge_raw = (ROOT.parent / "onset/gauge_route.json").read_bytes()
    cell = json.loads(gauge_raw)
    assert cell["manifest"] == one["manifest_sha256"] and cell["edge"] == [0, 16]
    pair = one["panels"]["-1"]["home"][:2]
    fit = calibration(pair)
    predicted = {f: predict(fit, f) for f in (-1, 0)}
    trials = {}
    for f in (-1, 0):
        local_obs = list(map(guide.bounds, one["panels"][str(f)]["home"]))
        guide_obs = list(map(guide.bounds, two["panels"][str(f)]["native"]))
        model = predicted[f]
        start = 2 if f == -1 else 0
        trials[str(f)] = dict(
            **model,
            local_held=match(local_obs[start:], model["local"][start:]),
            guide_held=match(guide_obs, model["guide"]),
            wrong_count=match(guide_obs, model["missing_wait"]),
            other_background=match(guide_obs, predicted[-1 - f]["guide"]),
        )
    # Drop the second setting's branch restriction. Exhibit a distinct
    # interaction indistinguishable on the two exact central frequencies.
    g, d = invert(sum(fit["crossing"]) / 2, pi - sum(fit["folded"]) / 2)
    return dict(
        manifests=[o["manifest_sha256"] for o in (one, two)],
        sha256=[sha256(x).hexdigest() for x in raw],
        readings=pair,
        fit=fit,
        trials=trials,
        alternate_contact=dict(
            g=g, d=d, w0=hypot(g, 3 * d / 2), first_zero=(1 - local(g, 3 * d)[0]) ** 2
        ),
        delivery=delivery(fit),
        delivery_sha256=sha256(gauge_raw).hexdigest(),
        rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
