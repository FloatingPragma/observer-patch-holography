"""Recover a shape from equal readings on individual clocks.

The measured comparisons are ordered bins. Identifying tied bins with
equal Euclidean ranges is an additional calibration. No receiver obtains
another's times or a predicted field direction in the inverse.
"""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise, permutations
from math import acos, degrees, sqrt

import numpy as np

from . import contact_walk as walk
from . import return_reader, visit_clock
from .registration import HERE, digest

SITES = walk.NAMES
PAIRS = ("AC", "BE", "DF")
# Twice the coefficients of u=(D-B)/2, h=(A-F)/2, k=(E-G)/2.
# This is the general solution of the three interior balances, C=0.
TWICE = np.array(
    [[-3, 2, 0], [-2, 0, 0], [0, 0, 0], [2, 0, 0], [3, 0, 2], [-3, -2, 0], [3, 0, -2]]
)


def crossings(records, side, source=SITES):
    """A gain at one end is a loss at its partner. Keep all attempts."""
    order = walk.programme(records)
    rates = Counter()
    for launch in source:
        mass = F(0)
        for den, *banks in records["one"][launch]:
            weight = F(1, den * len(source))
            mass += weight
            for i, log in banks[side].items():
                for j, (a, b) in zip(order[i], pairwise(log), strict=True):
                    if a != b:
                        rates[i + j if a == "1" else j + i] += weight
        assert mass == F(1, len(source))
    return rates


def check_balance(rates):
    """Test all three basis columns against observed outward crossings."""
    nodes = []
    for i, point in zip(SITES, TWICE, strict=True):
        others = [j for j in SITES if rates[i + j]]
        if len(others) < 2:
            continue
        for k in range(3):
            if sum(
                rates[i + j] * int(TWICE[SITES.index(j), k] - point[k]) for j in others
            ):
                return False
        nodes.append(i)
    return "".join(nodes) == "BCD"


def quadratic(i, j):
    a, b, c = map(int, TWICE[SITES.index(i)] - TWICE[SITES.index(j)])
    return (a * a, b * b, c * c, 2 * a * b, 2 * a * c, 2 * b * c)


def select(times, team):
    """Only contrasts within one sender enter. Units and offsets may differ."""
    return {i + j: times[i + j] for i in team for j in SITES if i != j}


def equations(times):
    for i in SITES:
        for j, k in combinations(SITES.replace(i, ""), 2):
            if i + j in times and i + k in times and times[i + j] == times[i + k]:
                yield (
                    i + j + k,
                    [
                        F(a - b)
                        for a, b in zip(quadratic(i, j), quadratic(i, k), strict=True)
                    ],
                )


def solve(times):
    """Exact row reduction with |u|^2 = 1. Return the independent ties."""
    rows = {0: [F(1)] + [F(0)] * 5 + [F(1)]}
    used = []
    for tag, row in equations(times):
        row.append(F(0))
        for p, r in sorted(rows.items()):
            row = [a - row[p] * b for a, b in zip(row, r, strict=True)]
        p = next((i for i, x in enumerate(row) if x), None)
        if p is None:
            continue
        if p == 6:
            raise ValueError("Inconsistent ties")
        row = [a / row[p] for a in row]
        for i, r in list(rows.items()):
            rows[i] = [a - r[p] * b for a, b in zip(r, row, strict=True)]
        rows[p] = row
        used.append(tag)
    return used, [rows[i][-1] for i in range(6)] if len(rows) == 6 else None


def frame(coefficients, origin, pilot):
    u, h, k, a, b, c = map(float, coefficients)
    gram = np.array([[u, a, b], [a, h, c], [b, c, k]])
    xyz = TWICE @ np.linalg.cholesky(gram) / 2
    xyz -= xyz[SITES.index(origin)].copy()
    axes = xyz[[SITES.index(i) for i in pilot]]
    assert abs(np.linalg.det(axes)) > 0.1
    # The triangular frame has positive diagonal. This fixes the signs
    # of the three axes even on systems with different QR conventions.
    return xyz @ np.linalg.solve(axes, np.linalg.cholesky(axes @ axes.T))


def check_order(times, points):
    predictions = {}
    mismatch = []
    for i, pos in zip(SITES, points, strict=True):
        d2 = dict(zip(SITES, np.sum((points - pos) ** 2, axis=1), strict=True))
        for j, k in combinations(SITES.replace(i, ""), 2):
            v = times[i + j] - times[i + k]
            w = round(float(d2[j] - d2[k]), 10)
            if np.sign(v) != np.sign(w):
                mismatch.append(i + j + k)
            predictions[i + j + k] = int(np.sign(w))
    return {
        "comparisons": len(predictions),
        "ties": list(predictions.values()).count(0),
        "mismatch": mismatch,
    }


def followup(original):
    """Only counts enter the reported times. Exact laws bound missing fronts."""
    new = json.loads((HERE / "range_order.json").read_bytes())
    for key in (
        "manifest_sha256",
        "sites",
        "registration_sha256",
        "contacts",
        "seed",
        "release",
        "run",
    ):
        assert new[key] == original[key]
    out = {}
    for name, rows in new["trials"].items():
        times = {}
        prob = []
        observed = []
        for word, panel in rows.items():
            counts = panel["counts"]
            assert sum(counts) == new["attempts_per_word"] and len(counts) == len(
                new["bins"]
            )
            t = return_reader.leading(counts[:-1])
            law = list(map(F, panel["probabilities"]))
            assert sum(law) == 1 and t == return_reader.leading(law)
            times[word] = t
            prob.append(law[t])
            observed.append(counts[t])
        simple = {s[:2]: t for s, t in times.items() if len(s) == 3}
        assert simple == {k: v[0] for k, v in original["seven_clocks"].items()}
        out[name] = {
            "first": simple,
            "other": {s: t for s, t in times.items() if len(s) > 3},
            "least_probability": str(min(prob)),
            "least_count": min(observed),
            "miss_exponent": int(min(prob) * new["attempts_per_word"]),
            "questions": len(rows),
        }
    return out


def agreement(charts, visits):
    clocks = json.loads((HERE / "visit_clock.json").read_bytes())
    assert clocks["visit_sha256"] == digest(visit_clock.FILE)
    interval = visit_clock.read_times(
        clocks["trials"][1]["paired_filters"], clocks["phase_checks"]
    )
    end = [SITES.index(i) for i in "AFEG"]
    matches = {}
    for i, j in permutations(charts, 2):
        x, y = charts[i], charts[j]
        a, b = x[end], y[end]
        rot = np.linalg.solve(a[1:] - a[0], b[1:] - b[0])
        offset = b[0] - a[0] @ rot
        assert np.max(abs(rot.T @ rot - np.eye(3))) < 1e-12
        assert np.max(abs(x @ rot + offset - y)) < 1e-12
        matches[i, j] = rot, offset
    # A separate monitored history. One bank sees A,C,E,F,G and the
    # other sees B,D. Neither gets the launch label or the other tape.
    order = walk.programme(visits)
    example = None
    located = 0
    total = 0
    for rows in visits["two"].values():
        for den, *banks in rows:
            total += 1
            starts = [walk.infer_launch(order, bank) for bank in banks]
            if any(len(start) != 1 for start in starts):
                continue
            trails = [
                walk.follow(order, bank, start[0], 2)
                for bank, start in zip(banks, starts, strict=True)
            ]
            labels = [
                s[0] + "".join(site for _, site, _, _ in trail)
                for s, trail in zip(starts, trails, strict=True)
            ]
            assert labels[0] == labels[1]
            located += 1
            vectors = []
            for team, word, trail in zip(PAIRS[:2], labels, trails, strict=True):
                path = charts[team][[SITES.index(i) for i in word]]
                dt = np.array([interval[e] for _, _, e, _ in trail])
                vectors.append((path, np.diff(path, axis=0) / dt[:, None]))
            (x, v), (y, w) = vectors
            rotation, shift = matches[PAIRS[:2]]
            assert np.allclose(x @ rotation + shift, y, atol=1e-12, rtol=0)
            assert np.allclose(v @ rotation, w, atol=1e-12, rtol=0)
            if labels[0] == "ABCDE":
                assert example is None
                example = {
                    "word": labels[0],
                    "chance_given_A": f"1/{den}",
                    "speeds": np.linalg.norm(v, axis=1).tolist(),
                    "steps": np.diff(x, axis=0).tolist(),
                    "angle_between_first_two": degrees(
                        acos(v[0] @ v[1] / np.linalg.norm(v[0]) / np.linalg.norm(v[1]))
                    ),
                    "velocities_AC": v.tolist(),
                    "velocities_BE": w.tolist(),
                }
    assert example
    rot, shift = matches[PAIRS[:2]]
    return {
        "frames": len(matches),
        "located": located,
        "ambiguous": total - located,
        "example": example,
        "rotation": rot.tolist(),
        "offset": shift.tolist(),
    }


def optical(points):
    """Comoving, prompt optical relays. Distances in BC units.

    The coordinates are a candidate spatial interpretation. The derived
    lengths predict return order for any increasing local clock with
    adequate resolution. No simulated mark time enters this calculation.
    """
    d = np.linalg.norm(points[:, None] - points[None], axis=2)
    return {
        word: float(
            sum(d[SITES.index(i), SITES.index(j)] for i, j in pairwise(word)) / d[1, 2]
        )
        for word in ("BDB", "BABAB", "BCDB", "BDCB", "BCBCB", "ADA", "ABABA")
    }


def controls(times, manifest):
    sky = json.loads((HERE / "inside_overlap.json").read_bytes())
    survey = json.loads((HERE / "pilot_space.json").read_bytes())
    assert sky["manifest_sha256"] == survey["manifest_sha256"] == manifest
    assert survey["comparison"]["sites"] == SITES
    assert sky["aperture"] == SITES and sky["C"][0] == SITES
    cut = np.array(sky["cut_delays"][0][0])
    port = cut - cut.mean(axis=1, keepdims=True)
    field = np.array(survey["comparison"]["locations"])
    plane = TWICE @ np.array([[0.5, 0], [0, sqrt(3) / 4], [0, sqrt(3) / 4]])
    answers = {}
    for name, coords in (("signed", field), ("port", port), ("coarse_plane", plane)):
        d = coords - coords[2]
        a, b = d[1], d[3]
        drift = np.linalg.norm(a + b) / (np.linalg.norm(a) + np.linalg.norm(b))
        answers[name] = dict(
            check_order(times, coords),
            relative_mean_C=float(drift),
            prompt_paths=optical(coords),
        )
    return answers


def run():
    first = return_reader.read()
    visits = visit_clock.read()
    assert (
        visits["sites"] == first["sites"]
        and visits["manifest_sha256"] == first["manifest_sha256"]
    )
    rates, cross = [crossings(visits, b) for b in range(2)]
    assert rates == cross and check_balance(rates)
    other = crossings(visits, 0, "C")
    assert other == crossings(visits, 1, "C") and not check_balance(other)
    # The first survey uses colour 2 at the first local encounter.
    # The two other pairs use counts from distinct launchers in the
    # colour 3 follow-up at the last local encounter.
    tests = followup(first)
    base = {k: v[0] for k, v in first["seven_clocks"].items()}
    charts = {}
    teams = {}
    for pair, reference, pilot in zip(
        PAIRS,
        (base, tests["last"]["first"], tests["every_remote"]["first"]),
        ("CEG", "ACE", "GCF"),
        strict=True,
    ):
        used, coef = solve(select(reference, pair))
        assert coef and len(used) == 5
        p = frame(coef, pair[0], pilot)
        charts[pair] = p
        teams[pair] = {
            "ties": used,
            "unit_gram": list(map(str, coef)),
            "positions": p.tolist(),
            "check": check_order(reference, p),
        }
    minimal = []
    for size in (1, 2):
        for members in combinations(SITES, size):
            group = "".join(members)
            if solve(select(base, group))[1] is not None:
                minimal.append(group)
    d2 = np.sum((p[:, None] - p[None]) ** 2, axis=2)
    return {
        "manifest_sha256": first["manifest_sha256"],
        "sites": first["sites"],
        "sha256": {
            k: digest(HERE / (k + ".json"))
            for k in (
                "range_order",
                "return_words",
                "encounters",
                "visit_clock",
                "inside_overlap",
                "pilot_space",
            )
        },
        "transfers": {k: str(v) for k, v in sorted(rates.items())},
        "only_C": {k: str(v) for k, v in sorted(other.items())},
        "minimal": minimal,
        "teams": teams,
        "prompt_paths": optical(charts["AC"]),
        "squared_ranges": d2.round(10).tolist(),
        "motion": agreement(charts, visits),
        "alternatives": controls(base, first["manifest_sha256"]),
        "timing": tests,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
