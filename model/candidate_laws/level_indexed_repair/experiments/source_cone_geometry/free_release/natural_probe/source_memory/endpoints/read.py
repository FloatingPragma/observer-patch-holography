"""Infer the endpoints from two purchased door surveys before opening the flight."""

from collections import defaultdict
import gzip
import json
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))


def load(file):
    return json.loads(gzip.decompress(file.read_bytes()))


def constants(chart, sink, cal):
    homes = sorted(chart)
    exits = [(u, k) for u in homes for k, v in enumerate(chart[u][0]) if v == sink]
    assert exits == list(map(tuple, cal["exits"]))
    scales = cal["scales"]
    dimensions = len(exits)
    assert dimensions == len(scales) and all(s > 0 for s in scales)
    weights = {h: tuple(r) for h, r in zip(homes, cal["coefficients"], strict=True)}
    for k, e in enumerate(exits):
        weights[e] = tuple(s if j == k else 0 for j, s in enumerate(scales))
    edges = {
        u: tuple((u, k) if v == sink else v for k, v in enumerate(chart[u][0]))
        for u in homes
    }
    # Every working home has a directed route to a collector, so the
    # maximum principle uniquely fixes the harmonic solution.
    visited = set(exits)
    while True:
        larger = visited | {u for u in homes if any(v in visited for v in edges[u])}
        if larger == visited:
            break
        visited = larger
    assert set(homes) <= visited
    for h in homes:
        assert len(weights[h]) == dimensions and all(
            0 <= n <= m for n, m in zip(weights[h], scales, strict=True)
        )
        assert all(
            3 * x == sum(weights[v][j] for v in edges[h])
            for j, x in enumerate(weights[h])
        )
    return edges, weights


def survey_score(edges, weights, before, after, masked):
    score = [0] * len(next(iter(weights.values())))
    for h, a in before.items():
        if h in masked:
            continue
        for step in range((after[h] - a) % 3):
            v = edges[h][(a + step) % 3]
            for i, x in enumerate(weights[h]):
                score[i] += weights[v][i] - x
    return tuple(score)


def matching_pairs(chart, weights, scores):
    by_value = defaultdict(list)
    for endpoint, coords in weights.items():
        by_value[coords].append(endpoint)
    return {
        (s, t)
        for score in scores
        for s in chart
        for t in by_value.get(
            tuple(x + d for x, d in zip(weights[s], score, strict=True)), ()
        )
    }


def decode(chart, sink, edges, weights, surveys, masked=()):
    before, after = [LAB["survey"](book, chart, sink) for book in surveys]
    score = survey_score(edges, weights, before, after, masked)
    if not masked:
        return matching_pairs(chart, weights, [score]), score
    # The data presented to the inverse reader omit BOTH door positions
    # at these homes. Any of three one-step changes or their negatives,
    # or zero, is possible before comparing the observed endpoints.
    zero = tuple(0 for _ in score)
    choices = []
    for h in masked:
        options = {zero}
        for v in edges[h]:
            diff = tuple(y - x for y, x in zip(weights[v], weights[h], strict=True))
            options.add(diff)
            options.add(tuple(-x for x in diff))
        choices.append(options)
    scores = {
        tuple(sum(z) for z in zip(score, *missing, strict=True))
        for missing in product(*choices)
    }
    return matching_pairs(chart, weights, scores), score


def verify(level):
    cal = load(HERE / "scores.json.gz")[level]
    controls = load(HERE / "controls.json.gz")[level]
    reports = {}
    for filename in ("books", "late"):
        row = load(HERE.parent / (filename + ".json.gz"))[level]
        chart = {int(h): v for h, v in row["chart"].items()}
        sink = row["sink"]
        edges, weights = constants(chart, sink, cal)
        whole = decode(chart, sink, edges, weights, row["survey"])
        matches, score = whole
        # Read the paid history only after receiving the complete list.
        a = row["source"]
        walk, ending = LAB["flight"](row["formation"], a, chart, sink)
        assert ending == row["target"] and matches == {(a, ending)}
        outside, _ = decode(chart, sink, edges, weights, row["survey"], (a, ending))
        assert (
            len(outside)
            == {
                ("1", "books"): 8,
                ("1", "late"): 16,
                ("2", "books"): 8,
                ("2", "late"): 12,
            }[level, filename]
        )
        assert (a, ending) in outside and all(
            src in {a, *edges[a]} and dst in {ending, *edges[ending]}
            for src, dst in outside
        )
        print("with both local surveys hidden:", len(outside), "pairs")
        print(level, filename, "pair", a, ending, "candidates", len(matches))
        reports[filename] = whole
    matches, zero = decode(chart, sink, edges, weights, [row["survey"][0]] * 2)
    assert not any(zero) and all((s, s) in matches for s in chart)
    assert controls["source"] == row["source"] and controls["target"] == row["target"]
    for prior, case in controls["runs"].items():
        matches, score = decode(chart, sink, edges, weights, case["surveys"])
        prelude, end = LAB["flight"](case["prelude"], int(prior), chart, sink)
        assert end == sink
        path, end = LAB["flight"](case["flight"], a, chart, sink)
        endpoint = end if end != sink else path[-1][:2]
        assert matches == {(a, endpoint)}
        if endpoint == row["target"]:
            assert score == reports["late"][1]
        print(
            level,
            "prelude at",
            prior,
            "pair",
            a,
            endpoint,
            "candidates",
            len(matches),
            "length",
            len(path),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in ("1", "2"):
        verify(level)
