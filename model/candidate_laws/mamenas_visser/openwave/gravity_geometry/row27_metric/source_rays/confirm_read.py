"""Held changes of total received material and its normalized split between natural outlets."""

from collections import Counter
import hashlib
import json
import math
from zipfile import ZipFile


def mean_bound(total, squares, n, maximum, log):
    """Two-sided Bernstein bound with an independently valid second-moment ceiling."""
    v = min(maximum**2, squares / n + maximum**2 * math.sqrt(log / (2 * n)))
    radius = math.sqrt(2 * v * log / n) + 4 * maximum * log / (3 * n)
    return {
        "estimate": total / n,
        "interval": [total / n - radius, total / n + radius],
        "empirical_second_moment": squares / n,
        "second_moment_upper": v,
    }


def ratio_band(cross, high, low):
    if min(high[0], low[0]) <= 0:
        return None
    d = (high[0] * low[0], high[1] * low[1])
    vals = [v / w for v in cross["interval"] for w in d]
    return [min(vals), max(vals)]


def multiply(x, y):
    values = [a * b for a in x for b in y]
    return min(values), max(values)


def stratified_fraction(pulse, obs, arms, add):
    """Expand the determinant before bounding it; the quiet-quiet term cancels exactly."""
    low_weights = (29 / 72, 19 / 72, 19 / 72, 5 / 72)
    high_weights = (35 / 72, 13 / 72, 13 / 72, 11 / 72)
    emissions = []
    for src in range(4):
        emissions.append(
            [
                add(
                    [
                        (1, arms[pulse, src, 1, obs][axis]),
                        (-1, arms[pulse, src, 0, obs][axis]),
                    ]
                )
                for axis in ("A", "B")
            ]
        )
    pieces = []
    for i in range(4):
        for j in range(i + 1, 4):
            hi, lw = emissions[i], emissions[j]
            pos = multiply(hi[0]["interval"], lw[1]["interval"])
            neg = multiply(lw[0]["interval"], hi[1]["interval"])
            value = (
                hi[0]["estimate"] * lw[1]["estimate"]
                - lw[0]["estimate"] * hi[1]["estimate"]
            )
            coeff = high_weights[i] * low_weights[j] - high_weights[j] * low_weights[i]
            pieces.append((coeff, (value, pos[0] - neg[1], pos[1] - neg[0])))
    det = add(pieces)
    totals = []
    for w in (high_weights, low_weights):
        terms = [
            (w[i], (rec["estimate"], *rec["interval"]))
            for i, channels in enumerate(emissions)
            for rec in channels
        ]
        totals.append(add(terms))
    return {
        "determinant": det,
        "fraction_estimate": det["estimate"]
        / (totals[0]["estimate"] * totals[1]["estimate"]),
        "interval": ratio_band(det, totals[0]["interval"], totals[1]["interval"]),
        "source_totals": totals,
    }


def reduce(directory, gaps, need, interval, add):
    mask = bytes([int(t <= 8) for t in range(256)])
    # Nested simultaneous allocations cover all individual clock and count
    # checks in the 200 planned comparisons, including four binary clock reads.
    log = math.log(2 * 2000 / 0.01)
    arms = {}
    binary = {}
    reports = {}
    clock_max = 0.0
    expected = {"source.json"}
    checks = 0
    with ZipFile(directory / "confirmation.zip") as z:
        meta = json.loads(z.read("source.json"))
        need(
            meta["design_sha256"]
            == hashlib.sha256((directory / "CONFIRM.md").read_bytes()).hexdigest(),
            "normalized held protocol",
        )
        for pulse in (0, 1):
            for src in range(6):
                for rel in range(2):
                    key = f"{pulse}-{src}-{rel}"
                    expected.add(key)
                    raw = z.read(key)
                    n = len(raw) // 7
                    labels = Counter(raw[::7])
                    weights = (
                        ((29, 19, 19, 5), (35, 13, 13, 11))[src - 4]
                        if src >= 4
                        else tuple(72 * int(s == src) for s in range(4))
                    )
                    for label, weight in enumerate(weights):
                        lower, upper = interval(labels[label], n, log)
                        need(
                            lower <= weight / 72 <= upper,
                            "held illumination source labels",
                        )
                        checks += 1
                    need(
                        len(raw) == 7 * n and n == (32768 if src < 4 else 131072),
                        "angular normalization enrollment",
                    )
                    for ii in (0, 1):
                        times = [raw[o::7] for o in (1 + 2 * ii, 2 + 2 * ii)]
                        need(
                            all(min(t) >= 1 and max(t) <= 9 for t in times),
                            "eight-opportunity timeout",
                        )
                        a, b = [r.translate(mask) for r in times]
                        joint = bytes((x << 1) + y for x, y in zip(a, b))
                        h = Counter(joint)
                        binary[pulse, src, rel, ii] = joint
                        ka = a.count(1)
                        kb = b.count(1)
                        ia = interval(h[2], n, log)
                        ib = interval(h[1], n, log)
                        arms[pulse, src, rel, ii] = {
                            "A": (ka / n, *interval(ka, n, log)),
                            "B": (kb / n, *interval(kb, n, log)),
                            "difference": ((ka - kb) / n, ia[0] - ib[1], ia[1] - ib[0]),
                        }
                        checks += 4
                    for j in range(2):
                        hist = Counter(raw[1 + j :: 7])
                        word = raw[5 + j :: 7]
                        need(max(word) < 16, "held clock output domain")
                        for b in range(4):
                            cal = gaps[b // 2]
                            omega = cal["angle"]
                            fun = (math.cos, math.sin)[b % 2]
                            p = (
                                sum(
                                    count * (1 + fun(omega * min(t, 8))) / 2
                                    for t, count in hist.items()
                                )
                                / n
                            )
                            q = (
                                sum(
                                    count
                                    for bit, count in Counter(word).items()
                                    if bit >> b & 1
                                )
                                / n
                            )
                            err = abs(q - p)
                            clock_max = max(clock_max, err)
                            need(
                                err
                                <= math.sqrt(log / (2 * n))
                                + 4
                                * max(
                                    omega - cal["joint_99"][0],
                                    cal["joint_99"][1] - omega,
                                ),
                                "short-window stopped hands disagree",
                            )
                            checks += 1
        need(set(z.namelist()) == expected, "lost confirmatory source arms")
    for pulse in range(2):
        for obs in range(2):
            result = {}
            for src in (2, 4, 5):
                private = {}
                for axis in ("A", "B", "difference"):
                    private[axis] = add(
                        [
                            (sg, arms[pulse, src, rel, obs][axis])
                            for rel, sg in ((1, 1), (0, -1))
                        ]
                    )
                at_a, at_b = private["A"], private["B"]
                total = at_a["estimate"] + at_b["estimate"]
                tb = [at_a["interval"][i] + at_b["interval"][i] for i in (0, 1)]
                need(
                    min(at_a["interval"][0], at_b["interval"][0]) > 0,
                    "unidentified nonnegative angular flux",
                )
                private["total"] = {"estimate": total, "interval": tb}
                private["A_fraction"] = {
                    "estimate": at_a["estimate"] / total,
                    "interval": [
                        at_a["interval"][0]
                        / (at_a["interval"][0] + at_b["interval"][1]),
                        at_a["interval"][1]
                        / (at_a["interval"][1] + at_b["interval"][0]),
                    ],
                }
                result[("quiet", "low", "high")[(2, 4, 5).index(src)]] = private
            sigma = squares = cross = csq = 0
            n = 131072
            values = [binary[pulse, src, rel, obs] for src in (5, 4) for rel in (1, 0)]
            for h1, h0, l1, l0 in zip(*values):
                a, b = (h1 >> 1) - (h0 >> 1), (h1 & 1) - (h0 & 1)
                c, d = (l1 >> 1) - (l0 >> 1), (l1 & 1) - (l0 & 1)
                v = a - b - c + d
                q = a * d - c * b
                sigma += v
                squares += v * v
                cross += q
                csq += q * q
            signed = mean_bound(sigma, squares, n, 4, log)
            product = mean_bound(cross, csq, n, 2, log)
            checks += 4
            norm = (
                result["high"]["A_fraction"]["estimate"]
                - result["low"]["A_fraction"]["estimate"]
            )
            high, low = result["high"]["total"], result["low"]["total"]
            # The paired cross mean is an unbiased independent-product estimate;
            # the product of full sample means is a second, numerically different estimate.
            bracket = ratio_band(product, high["interval"], low["interval"])
            need(bracket is not None, "unbounded normalization")
            result["raw_signed_source_change"] = signed
            result["paired_cross_product"] = product
            result["normalized_A_fraction_change"] = {
                "estimate_from_individual_fluxes": norm,
                "estimate_from_independent_quartets": product["estimate"]
                / (high["estimate"] * low["estimate"]),
                "interval": bracket,
            }
            result["quiet_fraction_prediction"] = {
                k: (
                    v * (-1 / 12)
                    if isinstance(v, float)
                    else sorted(y * (-1 / 12) for y in v)
                )
                for k, v in result["quiet"]["difference"].items()
            }
            residual = sq = 0
            v = [binary[pulse, src, r, obs] for src in (0, 1, 3) for r in (1, 0)]
            scalar = (0, -1, 1, 0)
            for a, b, c, d, e, f in zip(*v):
                u = (
                    scalar[a]
                    - scalar[b]
                    - scalar[c]
                    + scalar[d]
                    + scalar[e]
                    - scalar[f]
                )
                residual += u
                sq += u * u
            bounded = mean_bound(residual, sq, 32768, 6, log)
            result["three_active_source_residual"] = {
                "estimate": bounded["estimate"] / 12,
                "interval": [k / 12 for k in bounded["interval"]],
            }
            stratified = stratified_fraction(pulse, obs, arms, add)
            need(stratified["interval"] is not None, "stratified outlet normalization")
            intersection = [
                max(bracket[0], stratified["interval"][0]),
                min(bracket[1], stratified["interval"][1]),
            ]
            need(
                intersection[0] <= intersection[1],
                "independent mixture and four-stratum angular predictions disagree",
            )
            result["normalized_from_four_pure_pairs"] = stratified
            result["jointly_admitted_fraction_change"] = intersection
            checks += 2
            reports[
                f"{('sector', 'polarization')[pulse]}-{('internal', 'polarimeter')[obs]}"
            ] = result
    need(checks <= 2000, "registered arithmetic coverage")
    return {
        "histories": meta["histories"],
        "elementary_confidence_allocations": checks,
        "maximum_clock_probability_residual": clock_max,
        "deadline_sweeps": 8,
        "confirmed_direction": "level twelve, second natural junction, emitter slot 2",
        "outcomes": reports,
    }
