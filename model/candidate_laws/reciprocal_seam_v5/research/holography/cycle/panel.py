"""A minimum calibration of the measured 15-site ruler and a reversible agreement map."""

import json
from itertools import combinations, pairwise, product
from pathlib import Path

import numpy as np

from . import chart

ROOT = Path(__file__).resolve().parents[3]
ECHO = ROOT / "openwave" / "echo"
SURVEY = "8f25c1afc21997f6be24f2600d18d419a986f8d4ae94ff9d99b10650326ff171"
PILOT = "5f428dc255508515295db69cfb8bad3b2c314b7b017050dcf6385771581a1eeb"
CENTRAL = "8c8aa7dcf048d5bab1dc88b43cf1b4fac323bef1c5204762af2e88a771d28dc7"
BASE = 1597150000
UNIT = 26
RING = tuple(x - BASE for x in chart.IDS[:6])
ECHO_POINTS = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1), (0, 1, 1), (0, 0, 1))


def read(path, pin):
    assert __debug__ and chart.stream.digest(path) == pin
    return json.loads(path.read_bytes())


def load():
    bank = read(ECHO / "survey.json", SURVEY)
    pilots = read(ECHO / "pilot.json", PILOT)
    reg = read(chart.HERE.parent / "receivers" / "central.json", CENTRAL)
    assert (
        bank["manifest"]
        == pilots["manifest"]
        == reg["manifest_sha256"]
        == chart.stream.PIN
    )
    assert (
        reg["joined_sha256"] == chart.assess.HASH and bank["short_address_base"] == BASE
    )
    points = {r["key"] - BASE: tuple(x) for r, x in reg["report"]}
    sites = bank["sites"]
    links = {
        tuple(sorted([a - BASE, b - BASE]))
        for a, b, kind, *_ in reg["pairs"]
        if kind != "abstain"
    }
    return bank, pilots, {k: points[k] for k in sites}, links


def measured(bank, links):
    sites = bank["sites"]
    delays = {}
    seen = set()
    for path, first, period, _, joint, changed, p, w, steps in bank["returns"]:
        assert len(path) == len(set(path)) and tuple(path) not in seen
        assert all(tuple(sorted(pair)) in links for pair in pairwise(path))
        seen.add(tuple(path))
        assert p > 0 and joint == changed and abs(w) > 1e-10
        assert period > 0 and 0 < steps and changed - first == period * steps
        pair = path[0], path[-1]
        delays[pair] = min(delays.get(pair, steps), steps)
    assert len(delays) == len(sites) * (len(sites) - 1)

    # Check completeness of the registered route menu independently.
    def paths(prefix):
        for j in sites:
            if j not in prefix and tuple(sorted((prefix[-1], j))) in links:
                yield (*prefix, j)
                yield from paths((*prefix, j))

    assert seen == {p for i in sites for p in paths((i,))}
    assert all(delays[a, b] == delays[b, a] for a, b in delays)
    d = np.array([[delays.get((i, j), 0) for j in sites] for i in sites], dtype=int)
    assert d.tolist() == bank["distance"] and is_metric(d)
    return d


def is_metric(d):
    return (
        np.all(d >= 0)
        and np.array_equal(d == 0, np.eye(len(d), dtype=bool))
        and np.array_equal(d.T, d)
        and all(np.all(d <= d[:, k, None] + d[k, None, :]) for k in range(len(d)))
    )


def basis(d):
    atomic = []
    maximal = []
    for a, b in combinations(range(len(d)), 2):
        others = [i for i in range(len(d)) if i not in (a, b)]
        if all(d[a, k] + d[k, b] > d[a, b] for k in others):
            atomic.append((a, b))
        if all(abs(d[a, k] - d[k, b]) < d[a, b] for k in others):
            maximal.append((a, b))
    return atomic, maximal


def infer(n, rows):
    """Only unordered pair labels and their positive lengths."""
    cap = sum(int(t) for _, _, t in rows) + 1
    high = np.full((n, n), cap, dtype=int)
    np.fill_diagonal(high, 0)
    for a, b, t in rows:
        high[a, b] = high[b, a] = t
    for k in range(n):
        high = np.minimum(high, high[:, k, None] + high[k, None, :])
    low = np.zeros_like(high)
    for a, b, t in rows:
        m = t - high[:, a, None] - high[b, None, :]
        low = np.maximum(low, np.maximum(m, m.T))
    if np.any(low > high):
        raise ValueError("inconsistent metric calibration")
    return low, high


def distance(x, y):
    return sum(abs(int(i) - int(j)) for i, j in zip(x, y, strict=True))


def placements(sites, d):
    """Enumerate from positive and negative shell coordinates without chart labels."""
    idx = {k: i for i, k in enumerate(sites)}
    pinned = dict(zip(RING, ECHO_POINTS, strict=True))
    todo = {}
    for k in sites:
        if k in pinned:
            continue
        r = d[idx[k], idx[RING[0]]]
        todo[k] = []
        for x in product(range(-r, r + 1), repeat=3):
            if all(distance(x, p) == d[idx[k], idx[j]] for j, p in pinned.items()):
                todo[k].append(x)

    def visit(assigned):
        if len(assigned) == len(sites):
            yield tuple(assigned[k] for k in sites)
            return
        k = next(j for j in sites if j not in assigned)
        for x in todo[k]:
            if all(distance(x, p) == d[idx[k], idx[j]] for j, p in assigned.items()):
                yield from visit({**assigned, k: x})

    yield from visit(pinned)


def swap_table(xyz, positions):
    """Complete the injection by disjoint transpositions on the code lattice."""
    table = {}
    for x, p in zip(xyz, positions, strict=True):
        start = tuple(map(int, chart.position(x, chart.ROBUST)))
        stop = tuple(int(t) * UNIT for t in p)
        assert np.array_equal(chart.recover(start, chart.ROBUST), x)
        inverse = chart.recover(stop, chart.ROBUST)
        assert np.array_equal(chart.position(inverse, chart.ROBUST), stop)
        assert start not in table and stop not in table
        if start != stop:
            table[start] = stop
            table[stop] = start
    return table


def patch(table, code):
    v = tuple(map(int, code))
    return table.get(v, v)


def residuals(sites, samples, d):
    p = np.array(samples)
    return [
        [sites[i], sites[j], int(d[i, j]), distance(p[i], p[j])]
        for i, j in combinations(range(len(d)), 2)
        if distance(p[i], p[j]) != UNIT * d[i, j]
    ]


def compare():
    survey, pilot, points, links = load()
    sites = survey["sites"]
    d = measured(survey, links)
    atomic, maximal = basis(d)
    chosen = sorted(set(atomic + maximal))
    rows = [(a, b, int(d[a, b])) for a, b in chosen]
    lo, hi = infer(len(sites), rows)
    assert np.array_equal(lo, hi) and np.array_equal(lo, d)
    for a, b, t in rows:
        alternative = d.copy()
        alternative[a, b] = alternative[b, a] = t + (1 if (a, b) in atomic else -1)
        assert is_metric(alternative)
    charts = list(placements(sites, lo))
    assert sorted(charts) == sorted(
        tuple(map(tuple, z)) for z in survey["integer_charts"]
    )
    assert len(charts) == 16
    all_points = list(points.values())
    before = [chart.position(x, chart.ROBUST) for x in all_points]
    failures = residuals(sites, before, d)
    checks = []
    for xyz in charts:
        table = swap_table(all_points, xyz)
        fixed = [patch(table, k) for k in before]
        assert not residuals(sites, fixed, d)
        assert len(table) == 18 and all(patch(table, v) == k for k, v in table.items())
        for x, key in zip(all_points, fixed, strict=True):
            assert np.array_equal(chart.recover(patch(table, key), chart.ROBUST), x)
        checks.append(len(table) // 2)
    # Distances measured by a comparison at an intermediate site, including the far end.
    samples = []
    for trial in pilot["panels"]:
        a = trial["sender"] - BASE
        for result in trial["results"]:
            b = result["mirror"] - BASE
            t = distance(before[sites.index(a)], before[sites.index(b)])
            elapsed = result["response_first"] - trial["first"]
            assert result["joint_first"] == result["response_first"]
            assert t * trial["period"] == elapsed * UNIT
            samples.append(abs(result["contrast_at_joint"]))
    # The independent norm obstruction uses just two additional sites.
    x = points[785]
    e, f, g, h = map(
        np.array,
        [
            points[1119],
            np.subtract(points[1117], points[1119]),
            points[1113],
            points[1106],
        ],
    )
    assert np.array_equal(x, 2 * f - e - g)
    assert np.array_equal(points[1107], h + f)
    required = [
        (1118, 1119, 1),
        (1119, 1117, 1),
        (1118, 1113, 1),
        (1118, 1106, 1),
        (1114, 1106, 4),
        (1119, 1115, 3),
        (1113, 1117, 3),
        (785, 1106, 1),
        (785, 1107, 2),
    ]
    assert all(d[sites.index(i), sites.index(j)] == t for i, j, t in required)
    return {
        "manifest": chart.stream.PIN,
        "survey": SURVEY,
        "pilot": PILOT,
        "central": CENTRAL,
        "base": BASE,
        "site_ids": sites,
        "panel_returns": len(survey["returns"]),
        "directed_minima": len(sites) * (len(sites) - 1),
        "pilot_verified": len(samples),
        "min_pilot_magnitude": min(samples),
        "atomic": [[sites[i], sites[j], int(d[i, j])] for i, j in atomic],
        "maximal": [[sites[i], sites[j], int(d[i, j])] for i, j in maximal],
        "determined_other_pairs": len(sites) * (len(sites) - 1) // 2 - len(rows),
        "support_witness": list(map(list, required)),
        "linear_misses_with_lengths_in_26ths": failures,
        "chart_count": len(charts),
        "swaps_per_chart": checks,
        "patched_misses": 0,
    }


if __name__ == "__main__":
    result = compare()
    (chart.HERE / "panel.json").write_text(json.dumps(result, indent=2) + "\n")
    print({k: v for k, v in result.items() if len(str(v)) < 90})
