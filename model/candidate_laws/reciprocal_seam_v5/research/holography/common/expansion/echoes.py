"""Geometric tests using the 678 matched route records, with exact rational controls."""

import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise, product
from math import log
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
SURVEY = "8f25c1afc21997f6be24f2600d18d419a986f8d4ae94ff9d99b10650326ff171"
PAIRS = ((1104, 1105), (1112, 1114), (1107, 1118), (785, 787), (796, 1106))


def load():
    assert __debug__
    receipt = LAW / "cloud/receipts/level202-r13952/manifest.json"
    assert sha256(receipt.read_bytes()).hexdigest() == PIN
    data = (LAW / "openwave/echo/survey.json").read_bytes()
    assert sha256(data).hexdigest() == SURVEY
    panel = json.loads(data)
    assert panel["manifest"] == PIN and panel["short_address_base"] == 1597150000
    bank = {}
    for path, first, period, mark, joint, changed, p, contrast, visits in panel[
        "returns"
    ]:
        assert first <= mark <= joint == changed
        assert (changed - first) == visits * period > 0
        assert p > 1e-10 and abs(contrast) > 1e-10
        bank[tuple(path)] = (first, period, visits, contrast)
    assert len(bank) == len(panel["returns"]) == 678
    return panel, bank


def extensions(bank):
    """Group detours by origin and last measured extension. Do not require its delay."""
    choices = defaultdict(list)
    for path in bank:
        if len(path) >= 3 and path[:-1] in bank:
            choices[(path[0], *path[-2:])].append(path)
    tests = defaultdict(list)
    for (_, j, k), paths in sorted(choices.items()):
        for p, q in combinations(paths, 2):
            if bank[p[:-1]][2] == bank[q[:-1]][2]:
                continue
            if bank[p[:-1]][2] > bank[q[:-1]][2]:
                p, q = q, p
            runs = [p[:-1], q[:-1], p, q]
            stations = {(r[1], *bank[r][:2]) for r in runs}
            a, b, c, d = [bank[r][2] for r in runs]
            tests[j, k].append(
                {
                    "sender": p[0],
                    "same_contact_phase": len(stations) == 1,
                    "visits": [a, b, c, d],
                    "extension_visits": [c - a, d - b],
                    "launch": sorted(stations),
                    "min_change": min(abs(bank[r][3]) for r in runs),
                    "paths": runs,
                }
            )
    return tests


def loops(tests):
    for j, k in sorted(tests):
        if j > k:
            yield from product(tests[j, k], tests.get((k, j), []))


def paired(bank):
    tests = extensions(bank)
    paired_tests = list(loops(tests))
    aligned = [
        (p, q)
        for p, q in paired_tests
        if p["same_contact_phase"] and q["same_contact_phase"]
    ]
    assert all(
        z["extension_visits"] == [1, 1] for group in tests.values() for z in group
    )
    chosen = [
        group
        for group in aligned
        if [(s["sender"], s["paths"][2][-2:]) for s in group]
        == [(1117, (1115, 1114)), (1107, (1114, 1115))]
    ]
    assert len(chosen) == 1
    p, q = chosen[0]
    assert p["visits"] == [4, 8, 5, 9] and q["visits"] == [5, 9, 6, 10]
    return {
        "detour_quartets": sum(map(len, tests.values())),
        "reversed_pairs": len(paired_tests),
        "same_first_contact_start_period_pairs": len(aligned),
        "same_start_period_pairs_by_segment": sorted(
            [
                list(k) + [n]
                for k, n in Counter(p["paths"][2][-2:] for p, _ in aligned).items()
            ]
        ),
        "witness": [p, q],
        "one_more_visit_control_flat_closure_ratio": "5/4",
    }


def direct(bank):
    """Use only ties in first changed delays, withholding the coordinate charts."""
    d = {}
    for path, (_, _, n, _) in bank.items():
        i, j = path[0], path[-1]
        d[i, j] = min(d.get((i, j), n), n)
    assert len(d) == 210 and all(d[i, j] == d[j, i] for i, j in d)
    equal = []
    for (a, b), (c, f) in combinations(PAIRS, 2):
        if d[a, c] != d[a, f] or d[b, c] != d[b, f]:
            a, b, c, f = c, f, a, b
        assert d[a, c] == d[a, f] and d[b, c] == d[b, f]
        equal.append([[a, b], [c, f], d[a, c], d[b, c]])
    center = 1118
    others = sorted(k for i, k in d if i == center and d[i, k] == 1)
    assert len(others) == 3 and all(d[a, b] == 2 for a, b in combinations(others, 2))
    extra = {}
    for a in others:
        b = min(
            k
            for i, k in d
            if i == a and k != center and d[i, k] == 1 and d[center, k] == 2
        )
        extra[str(a)] = b
    return {
        "orthogonal_pairs": PAIRS,
        "senders_targets_and_tied_visits": equal,
        "squared_coherence_lower_bound": "1/6",
        "star_center": center,
        "star_neighbor_and_second_neighbor": extra,
    }


def placements(panel, bank):
    """Independent geometric alternatives, using each supplied local placement."""
    charts = [
        dict(zip(panel["sites"], coords, strict=True))
        for coords in panel["integer_charts"]
    ]

    def sq(m, a, b):
        return sum((u - v) ** 2 for u, v in zip(m[a], m[b], strict=True))

    for path, (_, _, n, _) in bank.items():
        for m in charts:
            assert all(sq(m, a, b) == 1 for a, b in pairwise(path))
            assert n == sum(sq(m, a, b) for a, b in pairwise(path))
    variable = []
    for a, b in combinations(panel["sites"], 2):
        possible = sorted({sq(m, a, b) for m in charts})
        if len(possible) > 1:
            variable.append([a, b, possible])
    return {
        "placements": len(charts),
        "routes_checked": len(charts) * len(bank),
        "varying_squared_chords": variable,
    }


def window(q, n):
    """Length per link giving the specified first changed mark in every route."""
    y = [F(0)]
    for i in range(n):
        y.append(y[-1] + q**i)
    low = max((y[m - 1] / m, m) for m in range(1, n + 1))
    high = min((y[m] / m, m) for m in range(1, n + 1))
    return low, high


def allowed(q, n):
    (lo, _), (hi, _) = window(q, n)
    return lo < hi


def endpoint(n, x, y):
    fl = allowed(x, n)
    assert allowed(y, n) != fl
    for _ in range(42):
        mid = (x + y) / 2
        if allowed(mid, n) == fl:
            x = mid
        else:
            y = mid
    return {
        "bracket": [str(x), str(y)],
        "visits": [k for _, k in window(x, n)],
        "left_feasible": fl,
        "decimal": [float(x), float(y)],
    }


def censored(bank):
    hist = Counter(n for _, _, n, _ in bank.values())
    n = max(hist)
    assert set(hist) == set(range(1, n + 1))
    trials = []
    for q, s in [(F(19, 20), F(19, 25)), (F(1), F(19, 20)), (F(101, 100), F(49, 50))]:
        span = [sum(q**k for k in range(j)) for j in range(n + 1)]
        margins = [
            min(m * s - span[m - 1], span[m] - m * s) for _, _, m, _ in bank.values()
        ]
        assert min(margins) > 0
        trials.append(
            {
                "q": str(q),
                "link_roundtrip": str(s),
                "strict_min_margin": str(min(margins)),
                "hits": len(margins),
            }
        )
    return {
        "counts": sorted(hist.items()),
        "examples": trials,
        "expanding_q_min": endpoint(n, F(9, 10), F(1)),
        "contracting_q_max": endpoint(n, F(1), F(11, 10)),
    }


def turn_control():
    # c*X on each arm at its first endpoint. q is a square for exact arithmetic.
    # The extension ratio on either arm is 1, with a sign change at the midpoint.
    q = F(81, 100)
    z = F(10, 9) ** 5

    def optical(n):
        x = q**n
        return -x / (1 + z * x)

    r = (optical(5) - optical(1)) / (optical(4) - optical(0))
    assert r == 1 and z > 1 > z * q**5
    return {
        "q": str(q),
        "c_times_X": str(z),
        "ratio": str(r),
        "half_line_product": str(q * q),
    }


def controls():
    # Keep the first seven dates. Solve the last optical endpoint and get
    # its clock reading on two chosen exponentials. These are synthetic.
    cases = []
    for q in [F(99, 100), F(101, 100)]:
        qz = q**6 - q**4 + q**8
        a, b, c, d = q**4 - q**8, q**5 - q**9, q**5 - q**9, q**6 - qz
        assert b * d == a * c
        z = log(float(qz)) / log(float(q))
        assert (q < 1 and z > 10) or (q > 1 and z < 10)
        cases.append(
            {
                "q": str(q),
                "q_power_z": str(qz),
                "z": round(z, 10),
                "duration_ratio": round((z - 6) / 4, 10),
            }
        )
    return cases


def report():
    panel, bank = load()
    return {
        "manifest": PIN,
        "altered_clocks": controls(),
        "turning_interval": turn_control(),
        "survey": SURVEY,
        "detours": paired(bank),
        "direct": direct(bank),
        "guided": placements(panel, bank),
        "first_hit_only": censored(bank),
    }


if __name__ == "__main__":
    (HERE / "result.json").write_text(json.dumps(report(), indent=2) + "\n")
