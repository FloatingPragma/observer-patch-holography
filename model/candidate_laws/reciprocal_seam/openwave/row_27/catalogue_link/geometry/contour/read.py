"""Finite end, angular and signed-source controls in a supplied weak metric."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[3] / "row_26/catalogue_source/stress/total/retained"
L = 16
INNER, OUTER, PROBE = 2, 4, 8
SCALE = 10**12


def a(x):
    if isinstance(x, Q):
        return arb(x.numerator) / x.denominator
    return arb(x)


def interval(x):
    t = (a(x) * SCALE).floor().unique_fmpz()
    assert t is not None
    i = int(t)
    assert i <= x * SCALE <= i + 1
    return [i, i + 1]


def profile(source):
    rows = [x for x in source["profile"] if Q(x["work"])]
    assert len(rows) == 16
    out = []
    for i, row in enumerate(rows):
        x, y, z = Q(2 * (i % 4) - 3, 5), Q(2 * (i // 4) - 3, 5), Q((7 * i) % 17 - 8, 9)
        w = Q(row["voltage_difference"]) * Q(row["unit_dipole"]) / 12
        assert w == Q(row["work"]) and x * x + y * y < 1 and abs(z) < 1
        out.append((w, x, y, z))
    return out


def ray(atoms, r, sign):
    # x = sign*r. Positive bend points inwards at either azimuth.
    delay, lapse, bend = arb(0), arb(0), arb(0)
    for w, x, y, z in atoms:
        m = a(w)
        b = a(r - sign * x)
        u = b * b + a(y) ** 2
        for h in (a(L + z), a(L - z)):
            delay += 2 * m * (h / u.sqrt()).asinh()
            bend += 2 * m * b * h / (u * (u + h * h).sqrt())
        lapse -= m / (u + a(L + z) ** 2).sqrt()
    return dict(
        inward=bend,
        one_leg=delay,
        lower_lapse=lapse,
        proper_return=2 * delay + 4 * L * lapse,
    )


def release(atoms, sign):
    # Independent gradient of the time-time component at a stationary probe.
    result = arb(0)
    for w, x, y, z in atoms:
        b = a(PROBE - sign * x)
        u = b * b + a(y) ** 2 + a(z) ** 2
        result += a(w) * b / (u * u.sqrt())
    return result


def bounds(positive, negative):
    # End correction uses the absolute, rather than net, mass variation.
    i, o = INNER, OUTER
    d = L - 1
    tv = positive + negative
    rings = {}
    for r in (i, o):
        t = Q(1, r * r)
        lo = positive / (1 + t) - negative / (1 - t) - positive * Q(r * r, 2 * d * d)
        hi = positive / (1 - t) - negative / (1 + t) + negative * Q(r * r, 2 * d * d)
        assert 0 < lo < hi
        rings[r] = (a(4 * lo / r), a(4 * hi / r))
    logp = (a(o * o + 1) / (i * i + 1)).log() / 2
    logn = (a(o * o - 1) / (i * i - 1)).log() / 2
    cap = a(o * o - i * i) / (4 * d * d)
    drift = a(tv) * L * (o * o - i * i) / (4 * d**3)
    low = 8 * (a(positive) * (logp - cap) - a(negative) * logn - drift)
    high = 8 * (a(positive) * logn - a(negative) * (logp - cap) + drift)
    # Every source centre is within sqrt(2) of the origin.
    radius = a(2).sqrt() / PROBE
    minimum = (
        a(positive) / (1 + radius) ** 2 - a(negative) / (1 - radius) ** 2
    ) / PROBE**2
    assert low > 0 and high > low and minimum > 0
    return rings, (low, high), minimum


def mean(records, name):
    return sum(r[name] for r in records) / len(records)


def read_pair(atoms, positive, negative):
    angles, echo, motion = bounds(positive, negative)
    result = {}
    timed = []
    for radius in (INNER, OUTER):
        pair = [ray(atoms, radius, s) for s in (1, -1)]
        theta = mean(pair, "inward")
        assert angles[radius][0] < theta < angles[radius][1]
        timed.append(mean(pair, "proper_return"))
        result[str(radius)] = dict(
            paths=[{k: interval(x) for k, x in r.items()} for r in pair],
            pair_inward=interval(theta),
            any_placement_inward=[
                interval(angles[radius][0])[0],
                interval(angles[radius][1])[1],
            ],
        )
    observed = timed[0] - timed[1]
    assert echo[0] < observed < echo[1]
    releases = [release(atoms, s) for s in (1, -1)]
    assert min(releases) > motion
    return dict(
        rings=result,
        inner_minus_outer_proper_return=interval(observed),
        any_placement_return=[interval(echo[0])[0], interval(echo[1])[1]],
        inward_release=[interval(v) for v in releases],
        all_bearings_release_lower=interval(motion)[0],
    )


def run(full=False, prior=True):
    raw = (SOURCE / "readings.json").read_bytes()
    src = json.loads(raw)
    late_raw = (HERE.parent / "survey/late/readings.json").read_bytes()
    late = json.loads(late_raw)
    assert late["source_sha256"] == sha256(raw).hexdigest()
    if prior:
        from ..survey.late import read as clocks

        assert clocks.run(full) == late
    atoms = profile(src)
    positive = sum(max(w, Q()) for w, *_ in atoms)
    negative = sum(max(-w, Q()) for w, *_ in atoms)
    assert (
        positive - negative
        == Q(src["stationary_work"])
        == Q(late["recovered_field_work"])
        == Q(25, 1224)
    )
    assert positive + negative == Q(src["absolute_sum"]) == Q(5615, 124848)
    # Move positives to the far side for the +x ray and negatives to the near side.
    control = [(w, -Q(49, 50) if w > 0 else Q(49, 50), Q(), Q()) for w, *_ in atoms]
    with ctx.workprec(160):
        ordinary = read_pair(atoms, positive, negative)
        reversed_one = read_pair(control, positive, negative)
        assert reversed_one["rings"]["2"]["paths"][0]["inward"][1] < 0
        return dict(
            domain="Conditional static metric fixture only. No inferred positions, mass or coupling.",
            release=src["release"],
            run=src["run"],
            manifest_sha256=src["manifest_sha256"],
            source_sha256=sha256(raw).hexdigest(),
            clocks_sha256=sha256(late_raw).hexdigest(),
            G=1,
            c=1,
            L=L,
            probe_radius=PROBE,
            positive=str(positive),
            negative_magnitude=str(negative),
            work=str(positive - negative),
            absolute_sum=str(positive + negative),
            signed_atoms_w_x_y_z=[list(map(str, t)) for t in atoms],
            interval_denominator=SCALE,
            ideal_full_circle_log_term=interval(
                8 * a(positive - negative) * (a(OUTER) / INNER).log()
            ),
            supplied_positions=ordinary,
            rearranged=reversed_one,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    opts = parser.parse_args()
    result = run(opts.full)
    if opts.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print(
            "Verified the profile, finite echo, bearings and free probe in the metric control."
        )
    else:
        print(json.dumps(result, indent=2))
