"""Audit projections, independent predictions and the withheld paid comparisons."""

from collections import Counter
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import infer  # noqa: E402


def credits(graph, exits):
    result = dict.fromkeys(graph, 0)
    for u, row in graph.items():
        for v, n in zip(row, exits[u], strict=True):
            if v in result:
                result[v] += n
    return result


def bilateral(graph, reports, doors, end):
    # Only after the independent decoders finish, open both sets together.
    hand = doors.copy()
    for left, right in zip(*reports, strict=True):
        local = {}
        for lane, table in enumerate((left, right)):
            local.update(dict(zip(sorted(u for u in graph if u % 2 == lane), table, strict=True)))
        for u, (h, n, _, *ins) in local.items():
            assert hand[u] == h
            hand[u] = (h + n) % 3
            for v, k in zip(graph[u], infer.spread(h, n), strict=True):
                if v is not None:
                    assert k == local[v][3 + graph[v].index(u)]
    assert hand == end


def whole():
    data = infer.book(HERE / "spheres.json.gz")
    release = json.loads((HERE.parents[5] / "fixtures/release.json").read_bytes())
    original = {r["run"]: r["history"] for r in release["runs"]}
    assert [(r["level"], r["varied"]) for r in data] == [
        (level, varied) for level in range(4) for varied in (False, True)]
    table = [line.split("|")[1:-1] for line in (HERE / "README.md").read_text(
        encoding="utf-8").splitlines() if line.startswith("| ") and line[2].isdigit()]
    assert len(table) == len(data)
    sites = payments = misses = stale_misses = 0
    for case, row in zip(data, table, strict=True):
        level = case["level"]
        assert row[0].strip() == f"{level} {'varied' if case['varied'] else 'default'}"
        if not case["varied"]:
            assert case["history"] == original[f"LIR-01-WHOLE-L{level}"]
        graph = {int(u): row for u, row in case["graph"].items()}
        assert len(graph) == (38, 158, 638, 2550)[level]
        assert all(len(set(row)) == len(row) == 3 and
                   all(v is None or v % 2 != u % 2 and u in graph[v] for v in row)
                   for u, row in graph.items())
        assert all(len(infer.whole_menu(graph, lane)) == 3 for lane in (0, 1))
        reports = case["reports"]
        start, end = infer.decode(graph, 0, reports[0])
        assert (start, end) == infer.decode(graph, 1, reports[1])
        bilateral(graph, reports, start, end)
        trials = list(infer.challenges(graph))
        forecasts = [infer.predict(graph, end, g) for g in trials]
        stale = infer.predict(graph, start, trials[-1])
        readings = []
        for f, control in zip(forecasts, case["tests"], strict=True):
            assert [list(f[u]) for u in sorted(graph)] == control
            readings.append(credits(graph, f))
        a, b, joint, all_sites = readings
        old = credits(graph, stale)
        failure = sum(joint[u] != a[u] + b[u] for u in graph)
        changed = sum(old[u] != all_sites[u] for u in graph)
        assert [int(cell.replace(",", "")) for cell in row[1:]] == [
            *(reading[0] for reading in readings), failure, changed]
        sites += len(graph)
        payments += sum(sum(row.values()) for row in readings)
        misses += failure
        stale_misses += changed
        if level == 2 and not case["varied"]:
            assert max(graph) == 639
            assert [row[0] for row in readings] == [1, 2, 5, 839]
            assert [row[623] for row in readings[:3]] == [0, 0, 3]
            # Distance is to the union of single-release payers, counting
            # reciprocal working contacts, without a metric conversion.
            occupied = {u for u in graph if any(sum(f[u]) for f in forecasts[:2])}
            extra = {u for u in graph if joint[u]} - occupied
            assert sum(all(sum(f[u]) for f in forecasts[:2]) for u in graph) == 20
            assert len(extra) == 313
            reached = occupied
            for _ in range(8):
                assert 623 not in reached
                reached = reached | {v for u in reached for v in graph[u] if v is not None}
            assert extra <= reached and 623 in reached
        print(level, int(case["varied"]), len(graph), [sum(row.values()) for row in readings],
              [row[0] for row in readings], failure, changed, flush=True)
    assert (sites, payments, misses, stale_misses) == (6768, 4455761, 1314, 5932)


def patch():
    local = runpy.run_path(str(HERE.parents[1] / "check.py"))
    q, costs = local["calibrate"](infer.book(HERE.parents[2] / "books.json.gz"))
    graph = {u: local["contacts"](u) for u in costs}
    data = infer.book(HERE / "patch.json.gz")
    assert len(data) == 117
    new = {f"{seed}/{m}" for seed in range(7200, 7212)
           for m in ("blank", "plus", "minus", "opposite")}
    assert new <= data.keys()
    mounted = infer.book(HERE.parent / "books.json.gz")
    panel = runpy.run_path(str(HERE.parent / "books.py"))
    a, b = set(q), set(costs) - set(q)
    incoming = {int(k): row[1] for k, row in mounted["rosters"][0].items()}
    answers = {}
    misses = Counter()
    for key, (even, odd) in data.items():
        x, sx = infer.decode(graph, 0, even, (q, costs))
        y, sy = infer.decode(graph, 1, odd, (q, costs))
        assert x == y
        answers[key] = x
        misses["even"] += x != sx
        misses["odd"] += x != sy
    calibration = 0
    for key, x in answers.items():
        label, name = key.split("/")
        if key in new:
            delta = {"blank": 0, "plus": 1, "minus": -1, "opposite": 0}[name]
            assert x == (answers[f"{label}/blank"] + delta) % 3
        else:
            words = panel["decode"](mounted["cases"][f"0/{key}/0"]["words"])
            assert x == panel["read"](a, b, {u: words[u] for u in a}, incoming, costs, after=False)
            calibration += 1
    assert calibration == 69 and misses == {'even': 74, 'odd': 78}
    assert Counter(answers.values()) == {0: 37, 1: 41, 2: 39}
    print("Ordinary disjoint readings", len(data), Counter(answers.values()), "stale misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    whole()
    patch()
