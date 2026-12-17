"""Open the two codebooks only after the forecasts and both maps are fixed."""

import json
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations
from math import exp, pi, sqrt, tan
from math import factorial as fac

import numpy as np

from . import joint_audit, wave_source
from .light_motion import INTEGRAL
from .light_score import N, meter
from .registration import HERE, digest

FILES = (
    "light_blind",
    "light_motion",
    "light_capture",
    "light_score",
    "phase_chart",
    "compass_source",
    "echo_path",
    "echo_checks",
    "joint_score",
    "joint_passage",
    "joint_compare",
    "clock_triangle",
)


def advance(cfg, names, seam):
    """Forward rational field differences with no Gauss nodes or colour."""
    faces, rows = cfg["areas"], cfg["field"]
    values = [
        Q(3 * int((x, y) == tuple(seam)) - 3 * int((y, x) == tuple(seam)))
        for x, _, y, *_ in rows
    ]
    assert sum(map(abs, values)) == 3
    phi = [Q(0) for _ in faces]
    result = []
    for _ in range(4):
        ports = {}
        for v, (x, _, y, *_) in zip(values, rows, strict=True):
            ports[x, y], ports[y, x] = v, -v
        result.append({e: ports[names[e[0]], names[e[1]]] for e, *_ in cfg["links"]})
        for v, (*_, i, j) in zip(values, rows, strict=True):
            phi[i] -= v / 3
            if j >= 0:
                phi[j] += v / 3
        for p, (*_, i, j) in enumerate(rows):
            values[p] += (phi[i] / faces[i] - (phi[j] / faces[j] if j >= 0 else 0)) / 3
    return result


def cap():
    # One fraction varies in a disc of radius 5 around a real point.
    # The two path drive totals are at most 1 each, the terminal norm <=1.
    r = 5
    g = pi / 4
    peak = (
        g
        * g
        * (1 + r)
        * exp(
            2 * g * sqrt(r * r + 0.25) + (0.1 * 3 + 5 / 108) * r + 0.5 * (0.1 * r) ** 2
        )
    )
    return 10 * (1 + g * g / 2) ** 9 * peak * fac(6) ** 4 / (13 * fac(12) ** 2 * r**12)


def field_audit(raw, setup, order):
    a, _ = setup["source"]
    r, s, t = setup["guards"]
    survey = joint_audit.survey([(r, a), (s, a), (t, s), (s, a)])
    bounds = []
    err = {}
    for site, sample in raw["checks"].items():
        calc, limits = joint_audit.integral(survey, "P" + site, order, raw["lenses"])
        bounds.append(limits)
        # The unchanged source has half weight, including on misses.
        err[site] = abs(np.array(sample)[:, 0, :] / N - calc / 2).max()
    upper = np.ceil(np.array(bounds).max(axis=0) * 1e6) / 1e6
    assert np.all(upper <= [1, 1, 2, 0.1, 5]) and cap() < INTEGRAL
    assert max(err.values()) < 2e-8
    return {"max_bin_error": err, "caps": upper.tolist(), "integration_error": cap()}


def audit(book, lab, data, index):
    raw = data["light_blind"]
    mapping = lab["map"]
    series = lab["history"]
    reading = lab["motion"]["intervals"]
    queries = [meter(raw["checks"][s], index) for s in book]
    prob = np.array([m[4] for m in queries])
    field = np.array([m[0] for m in queries])
    p = np.array(series["probability"])
    z = np.array(series["field_real"]) + 1j * np.array(series["field_imag"])
    # At the final readout the nine separate direct tests are available.
    # Undo each inferred disjoint matching to test the earlier predictions.
    manual = [(prob, field)]
    visits = []
    for entry in reversed(reading):
        edges = []
        prob = prob.copy()
        field = field.copy()
        for link in entry["crossings"]:
            i, j = link["from"], link["to"]
            edges.append(book[i] + book[j])
            assert abs(prob[j] - link["weight"]) < lab["motion"]["weight_radius"] + 2e-7
            prob[i] += prob[j]
            prob[j] = 0
            field[i] += field[j]
            field[j] = 0
        visits.append(sorted(edges))
        manual.append((prob, field))
    q, y = map(np.array, zip(*reversed(manual), strict=True))
    ep, ez = np.max(abs(q - p)), np.max(abs(y - z))
    assert ep < series["probability_radius"] + 9 * 2e-8
    assert ez < series["field_radius"] + 9 * 3e-8
    seen = []
    for eye, tab in data["echo_path"]["receivers"].items():
        names = data["echo_checks"]["opened"][eye]["names"]
        for i, j in combinations(range(len(book)), 2):
            pair = "".join(sorted(chr(97 + names.index(book[t])) for t in (i, j)))
            seen.append((i, j, tab["squares"][pair]))
    for row in data["joint_compare"]["measurements"].values():
        for key, m in row.items():
            seen.append((book.index(key[0]), book.index(key[1]), m["measured"]))
    dist = max(abs(sqrt(mapping["raw_squares"][i][j]) - sqrt(v)) for i, j, v in seen)
    square = max(abs(mapping["squares"][i][j] - v) for i, j, v in seen)
    assert dist < mapping["distance_radius"] and mapping["resolved_words"]
    assert square < 0.000053 + mapping["word_square_radius"]
    return {
        "visits": visits[::-1],
        "probability_error": ep,
        "electric_error": ez,
        "distance_checks": len(seen),
        "raw_distance_error": dist,
        "word_square_error": square,
    }


def time_transfer(data):
    # Both darts occur on a common traced face, so the circulating
    # field and its pulses cannot change the local clock flux.
    chart = data["phase_chart"]
    launch = data["light_capture"]
    lookup = wave_source.fork.cached(chart["ports"])
    clocks = {"P": (1549354378, 1549354425), "W": (1549365877, 1549365879)}
    other = set(launch["source"] + launch["guards"]) | set(
        data["compass_source"]["names"].values()
    )
    result = {}
    for home, (x, y) in clocks.items():
        assert not other.intersection((x, y))
        other.update((x, y))
        (p,) = [k for k, q in lookup(x).items() if q == (y, True)]
        loop = list(wave_source.fork.cells(lookup, (x, p)))
        index = loop.index((y, wave_source.fork.OTHER[p]))
        assert all({x, y} != {a, b} for a, _, b, *_ in chart["support"]["field"])
        result[home] = {"edge": [x, y], "darts": len(loop), "reverse": index}
    return result


def exact_overlap(motion):
    # Optional common-arm refinement. No least-squares registration.
    a, b = motion["surveys"].values()
    match = motion["agreement"]["matching"]
    x = np.array(a["map"]["words"])
    y = np.array(b["map"]["words"])[match]
    basis = [int(np.flatnonzero((x == unit).all(axis=1))[0]) for unit in np.eye(3)]
    change = y[basis]
    assert np.array_equal(x @ change, y)
    assert np.array_equal(change @ change.T, np.eye(3))
    g = np.eye(3) * (1 + 1 / sqrt(5)) - np.ones((3, 3)) / sqrt(5)
    assert np.array_equal(g, change @ g @ change.T)
    gram_gap = max(np.max(abs(g - q["gram"])) for q in (a, b))
    assert gram_gap < 8e-7
    delta = x[:, None] - x[None, :]
    expected = ((delta @ g) * delta).sum(axis=2)
    # Distinct projections at the observed precision.
    assert all(t["map"]["resolved_words"] for t in (a, b))
    return {
        "frame": change.tolist(),
        "gram_gap": gram_gap,
        "squares": expected.tolist(),
    }


def make():
    data = {f: json.loads((HERE / (f + ".json")).read_bytes()) for f in FILES}
    digests = {f: digest(HERE / (f + ".json")) for f in FILES}
    raw, motion, launch = [data[k] for k in FILES[:3]]
    assert len({r["manifest_sha256"] for r in data.values()}) == 1
    assert motion["input"] == digests["light_blind"]
    assert data["light_score"]["input"] == digests["light_capture"]
    names = data["compass_source"]["names"]
    changed = advance(data["phase_chart"]["support"], names, launch["source"])
    assert all(v == 0 for row in changed[:3] for v in row.values())
    for lab, edge in zip("WT", launch["lenses"], strict=True):
        q = data["light_score"]["meters"][lab]
        assert (
            abs(tan(float(changed[-1][edge]) * launch["theta"] / 2) - q["gain"])
            < q["radius"]
        )
    letters = raw["opened"]
    assert (
        "".join(letters["W"][i] for i in motion["agreement"]["matching"])
        == letters["P"]
    )
    visits = data["joint_passage"]
    order = visits["opened"][visits["registered"]]
    opened = {}
    common = exact_overlap(motion)
    for j, home in enumerate("PW"):
        opened[home] = audit(letters[home], motion["surveys"][home], data, j)
        assert opened[home]["visits"] == [sorted(t) for t in order]
        perm = (
            list(range(9))
            if home == "P"
            else np.argsort(motion["agreement"]["matching"])
        )
        trial = deepcopy(motion["surveys"][home])
        trial["map"]["squares"] = np.array(common["squares"])[
            np.ix_(perm, perm)
        ].tolist()
        gap = audit(letters[home], trial, data, j)["word_square_error"]
        assert gap < 0.000053
        opened[home]["common_square_error"] = gap
    clocks = {home: data["joint_score"]["homes"][home]["interval"] for home in "PW"}
    for home, key in zip("PW", ("idle", "active"), strict=True):
        lo, hi = data["clock_triangle"]["calibration"][home][key]
        a, b = clocks[home]
        assert max(lo, a) < min(hi, b)
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "digests": digests,
        "last_change": {e: str(v) for e, v in changed[-1].items()},
        "opened": opened,
        "common": common,
        "isolated_clocks": time_transfer(data),
        "step_rates_if_transferred": {
            k: [1 / b, 1 / a] for k, (a, b) in clocks.items()
        },
        "forward": field_audit(raw, launch, order),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
