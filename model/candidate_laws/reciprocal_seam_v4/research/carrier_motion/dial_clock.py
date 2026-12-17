"""Seven local contact words, anonymous dates and all 21 modular comparisons.

Each decoder sees a single observer's questions on separate copies. Only
the generator and checks have the contact calendar or appointment keys.
"""

import json
from hashlib import sha256
from itertools import combinations, pairwise, product
from math import asin, log, pi, sqrt

import numpy as np

from . import cell_clock as c

DAYS = 5
WIDTH = 15
SHOTS = 2**16
# Six contacts, two sides, seventeen appointments and WIDTH local returns.
COUNT = 12 * len(c.MARKS) * WIDTH
ERROR = sqrt(log(2 * COUNT / 0.01) / (2 * SHOTS)) + c.EPS
SEED = 123521
PAIRS = list(combinations(range(7), 2))
CAP = 100
RATE = 2e-13  # Independent forward enclosure in test_dial_clock.py


def inputs(mounted=False):
    src, _, start, labels = c.w.apparatus(mounted)
    native = c.taps.native()
    U = c.taps.native_period()
    flags = labels == 1
    launch = start @ np.ones(20) / sqrt(20)
    second = U @ (U @ launch)
    # The seven reset tests are on independent copies.
    y = np.column_stack((launch, second[:, None] * flags))
    contact = []
    rates = []
    journey = []
    for t in range(c.FUTURE + 1):
        rates.append(flags.T @ (abs(y) ** 2))
        if t < c.WAIT + max(c.MARKS) + WIDTH:
            z = y[:, 0]
            steps = []
            for gate in native:
                z = gate @ z
                steps.append(flags.T @ (abs(z) ** 2))
            journey.append(steps)
        y = U @ y
    journey = np.asarray(journey)
    rates = np.rint(np.array(rates) * c.SCALE).astype(np.int64)
    for h in range(7):
        taps = []
        for layer, edges in enumerate(src["layers"]):
            for a, b in edges:
                i, j = a - 1, (b or 7) - 1
                if h in (i, j):
                    taps.append((layer, src["holders"][i + j - h]))
        contact.append(taps)
    rng = np.random.default_rng(SEED)
    panels = []
    for h, taps in enumerate(contact):
        # Each visit has one question per incident contact on separate copies.
        truth = dict(
            zip(
                map(str, rng.choice(100000, len(c.MARKS), replace=False)),
                c.MARKS,
                strict=True,
            )
        )
        keys = list(truth)
        rng.shuffle(keys)
        stream = journey[:, [l for l, _ in taps], h]
        assert (
            np.max(abs(stream[:, -1] - rates[1 : len(stream) + 1, h, 0] / c.SCALE))
            < c.EPS
        )
        first = c.WAIT - 1
        windows = {
            k: rng.binomial(
                SHOTS,
                stream[first + truth[k] : first + truth[k] + WIDTH].ravel().clip(0, 1),
            )
            for k in keys
        }
        motif = [name for _, name in taps]
        section = slice(c.WAIT, c.WAIT + 2 * c.N)
        survey = (rates[section, h, 0], int(rates[2, h, 0]), rates[section, h, h + 1])
        held = [int(rates[t, h, 0]) for t in (*range(19, 24), c.FUTURE)]
        early = None if len(taps) == 1 else stream[18:23, 0]
        branch = np.linalg.matrix_power(U, 19) @ launch
        change = sum(
            np.linalg.norm((U @ (branch * mask))[flags[:, h]]) ** 2
            for mask in (flags[:, h], ~flags[:, h])
        )
        panels.append((motif * WIDTH, windows, survey, truth, held, early, change))
    return json.loads(json.dumps(src)), panels


def synchronize(contacts, windows):
    """No matrices, carrier parameters, visit dates, launch name or phase."""
    d = contacts[1:].index(contacts[0]) + 1
    word = contacts[:d]
    if len(set(word)) != d or contacts != word * WIDTH:
        raise ValueError("Contact rotation")
    values = {k: v[d - 1 :: d] / SHOTS for k, v in windows.items()}
    edges = []
    best_reject = 1.0
    for a, x in values.items():
        for b, y in values.items():
            if a == b:
                continue
            for g in range(1, DAYS + 1):
                distance = float(abs(x[g:] - y[:-g]).max())
                if distance <= 2 * ERROR:
                    edges.append((a, b, g))
                else:
                    best_reject = min(best_reject, distance)
    # Each true consecutive gap must appear. Any path through the
    # accepted edges then has the same differences if a potential exists.
    dates = {next(iter(windows)): 0}
    for _ in windows:
        for a, b, g in edges:
            if a in dates:
                dates.setdefault(b, dates[a] + g)
            if b in dates:
                dates.setdefault(a, dates[b] - g)
    if len(set(dates.values())) != len(windows) or any(
        dates[b] - dates[a] != g for a, b, g in edges
    ):
        raise ValueError("Ambiguous windows")
    dates = {k: v - min(dates.values()) for k, v in dates.items()}
    order = sorted(dates, key=dates.get)
    if any((a, b, dates[b] - dates[a]) not in edges for a, b in pairwise(order)):
        raise ValueError("Coverage")
    return {
        "contact_word": word,
        "offsets": dates,
        "accepted": len(edges),
        "rejected_margin": best_reject - 2 * ERROR,
    }


def fold(x):
    return abs((x + pi) % (2 * pi) - pi)


def cuts(reports):
    """Try each incident contact for dating and for a joint visitor census."""
    rows = []
    margins = []
    for panel in reports:
        width = len(panel["contact_word"])
        series = {k: np.array(v) for k, v in panel["counts"].items()}
        for j in range(width):
            private = synchronize(
                [0] * WIDTH, {k: v[j::width] for k, v in series.items()}
            )
            assert private["offsets"] == panel["offsets"]
            margins.append(private["rejected_margin"])
        keys = sorted(series, key=panel["offsets"].get)
        rows.append(
            np.array([series[k] for k in keys]).reshape(len(keys), WIDTH, width) / SHOTS
        )
    good = []
    bad = []
    for idx in product(*(range(a.shape[-1]) for a in rows)):
        census = sum(a[:, :, j] for a, j in zip(rows, idx, strict=True))
        err = float(np.max(abs(census - 1)))
        if err <= len(rows) * ERROR:
            good.append({"choices": [j + 1 for j in idx], "error": err})
        else:
            bad.append(err)
    return {
        "all_contact_margin": min(margins),
        "threshold": len(rows) * ERROR,
        "passing": good,
        "rejected": len(bad),
        "least_rejected": min(bad),
    }


def identify(freq, ae):
    """Recover K7 incidence by all exact angle triangles, up to relabeling."""
    triangles = []
    margins = []
    for i, j, k in combinations(range(21), 3):
        residual = min(abs(fold(freq[i] + s * freq[j]) - freq[k]) for s in (-1, 1))
        if residual <= 3 * ae:
            triangles.append((i, j, k))
        else:
            margins.append(residual - 3 * ae)
    if len(triangles) != 35:
        raise ValueError("Folded resonance")
    nbr = [set() for _ in freq]
    for tri in triangles:
        for i in tri:
            nbr[i].update(set(tri) - {i})
    stars = set()
    for i, j, k in triangles:
        for a, b, r in ((i, j, k), (j, k, i), (k, i, j)):
            stars.add(frozenset(((nbr[a] & nbr[b]) - {r}) | {a, b}))
    if len(stars) != 7 or any(len(s) != 6 for s in stars):
        raise ValueError("Unresolved modes")
    stars = sorted(stars, key=sorted)
    idx = np.full((7, 7), -1)
    for i, j in PAIRS:
        (edge,) = stars[i] & stars[j]
        idx[i, j] = idx[j, i] = edge
    assert len({idx[i, j] for i, j in PAIRS}) == 21
    return idx, float(min(margins))


def gap(data, i, j):
    others = [k for k in range(7) if k not in (i, j)]
    lo, hi = data
    lower = max(log(lo[i, k] / hi[j, k]) for k in others)
    upper = min(log(hi[i, k] / lo[j, k]) for k in others)
    if upper < lower:
        raise ValueError("Disagreeing products")
    return lower, upper


def magnitudes(data):
    return np.array(
        [
            [max(0, l, -h), max(abs(l), abs(h))]
            for l, h in (gap(data, i, j) for i, j in PAIRS)
        ]
    )


def shortest(angles, ae):
    # Fix one phase and the overall conjugation. Distances to two
    # labelled modes determine every other sign in this record.
    phases = [0.0, angles[0, 1]]
    for i in range(2, 7):
        signs = [
            s
            for s in (-1, 1)
            if abs(fold(angles[0, 1] - s * angles[0, i]) - angles[1, i]) <= 3 * ae
        ]
        if len(signs) != 1:
            raise ValueError("Ambiguous orientation")
        phases.append(signs[0] * angles[0, i])
    p = np.sort(np.remainder(phases, 2 * pi))
    assert np.diff(np.r_[p, p[0] + 2 * pi]).min() > 2 * ae
    cuts = sorted(float(np.std(np.r_[p[i:], p[:i] + 2 * pi])) for i in range(7))
    assert cuts[1] - cuts[0] > 2 * ae
    return np.array([cuts[0] - ae, cuts[0] + ae]), cuts[1] - ae


def resolve(angles, ae, gaps):
    """Necessary simultaneous clock intervals for either sign and any lift."""
    left = [(0.0, float(CAP))]
    for (i, j), (lo, hi) in zip(PAIRS, gaps, strict=True):
        if lo <= 0:
            continue
        possible = []
        for n in range(2 + int(hi * CAP / (2 * pi))):
            for sign in (-1, 1):
                phase = 2 * pi * n + sign * angles[i, j]
                for a, b in left:
                    x, y = max(a, (phase - ae) / hi), min(b, (phase + ae) / lo)
                    if x <= y:
                        possible.append((x, y))
        left = possible
        if not left:
            break
    return left


def calibrate(series, hit, joint):
    z, inv, pos, cert = c.pencil(series / c.SCALE)
    loss = 2 * c.N * RATE
    e = (
        2
        * cert["condition"]
        * ((1 + cert["operator_norm"]) * loss / (cert["singular_lower"] - loss) + 1e-11)
    )
    assert e <= cert["root_error"]
    cert["root_error"] = e
    ae = 2 * asin(e / 2)
    freq = np.angle(z[pos])
    idx, margin = identify(freq, ae)

    def bounds(rates, eps):
        val = abs((inv @ rates)[pos])[idx]
        b = (
            np.linalg.norm(inv, 2)
            * (sqrt(2 * c.N) * eps + e * np.linalg.norm(np.arange(2 * c.N)))
            + 1e-10
        )
        if np.min(val) <= b:
            raise ValueError("Invisible mode")
        return np.stack([val - b, val + b]), b

    arrival, b = bounds(series / c.SCALE, RATE)
    ret, _ = bounds(joint / hit, 2 * RATE / (hit / c.SCALE))
    release = arrival**2 / ret[::-1]
    means = release.mean(axis=0)
    np.fill_diagonal(means, 1)
    order = np.argsort(-np.log(means).sum(axis=0))
    release = release[:, order][:, :, order]
    ret = ret[:, order][:, :, order]
    angles = freq[idx[order][:, order]]
    assert min(gap(release, i, j)[0] for i, j in PAIRS) > 0
    length, second = shortest(angles, ae)

    def conversion(gaps):
        # sum_{i<j}(x_i-x_j)^2 = 49 var(x)
        speed = np.linalg.norm(gaps, axis=0) / 7
        return (length / speed[::-1]).tolist()

    gaps = magnitudes(release)
    local = magnitudes(ret)
    own_ratio = np.linalg.norm(gaps, axis=0) / np.linalg.norm(local, axis=0)[::-1]
    principal = []
    for (i, j), (lo, hi) in zip(PAIRS, gaps, strict=True):
        principal.append([(angles[i, j] - ae) / hi, (angles[i, j] + ae) / lo])
    c0 = inv @ (series / c.SCALE)
    predictions = []
    for t in (*range(19, 24), c.FUTURE):
        n = t - c.WAIT
        predictions.append(
            [float(np.real(c0 @ (z**n))), float(sqrt(c.D) * b + abs(n) * e + c.EPS)]
        )
    return {
        "certificate": cert,
        "triangle_margin": margin,
        "shortest": length.tolist(),
        "runner_up_lower": second,
        "common_reference": conversion(gaps),
        "own_hit_reference": conversion(local),
        "own_to_common": own_ratio.tolist(),
        "hit_rate": hit / c.SCALE,
        "angles": [float(angles[i, j]) for i, j in PAIRS],
        "release_gaps": gaps.tolist(),
        "hit_gaps": local.tolist(),
        "principal": np.asarray(principal).tolist(),
        "common_possible": resolve(angles, ae, gaps),
        "own_possible": resolve(angles, ae, local),
        "forecast": predictions,
    }


def generate(mounted=False):
    source, panels = inputs(mounted)
    summaries = []
    for name, (contacts, windows, survey, truth, held, early, changed) in zip(
        source["holders"], panels, strict=True
    ):
        report = synchronize(contacts, windows)
        assert report["offsets"] == truth
        report.update(calibrate(*survey))
        held = np.array(held) / c.SCALE
        f = np.array(report["forecast"])
        assert np.all(abs(f[:, 0] - held) < f[:, 1])
        report.update(
            {
                "receiver": name,
                "counts": {k: v.tolist() for k, v in windows.items()},
                "survey_digest": sha256(
                    np.r_[survey[0], survey[1], survey[2]].astype("<i8").tobytes()
                ).hexdigest(),
                "held": held.tolist(),
                "early_max_error": None
                if early is None
                else float(max(abs(early - held[:5]))),
                "monitored_at_19": float(changed),
            }
        )
        summaries.append(report)
    common = np.array([s["common_reference"] for s in summaries])
    interval = [float(common[:, 0].max()), float(common[:, 1].min())]
    assert interval[0] < interval[1]
    speeds = np.array([np.linalg.norm(s["hit_gaps"], axis=0) / 7 for s in summaries])
    ratios = [(speeds[j] / speeds[i, ::-1]).tolist() for i, j in PAIRS]
    assert all(hi < 1 or lo > 1 for lo, hi in ratios)
    return {
        "source": source,
        "scope": "Computed terminal and joint rates for spectral calibration. Simulated counts for anonymous offsets. Repeated symmetric releases.",
        "count_per_setting": SHOTS,
        "settings": COUNT,
        "computed_rate_radius": RATE,
        "simultaneous_radius_99": ERROR,
        "maximum_gap": DAYS,
        "no_exact_flow_test_up_to": CAP,
        "pairs_zero_based": PAIRS,
        "common": interval,
        "joint_census": cuts(summaries),
        "own_ratios_i_over_j": ratios,
        "reports": summaries,
    }


if __name__ == "__main__":
    print(json.dumps(generate(), allow_nan=False, indent=1))
