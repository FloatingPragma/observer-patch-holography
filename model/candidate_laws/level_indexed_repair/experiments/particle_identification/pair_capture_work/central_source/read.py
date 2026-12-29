"""Trace one mobile surplus by matching each issue with its payee's next receipt."""

from collections import Counter, deque
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CENTER, CATCH = 389, 83


def ranges(chart, origin):
    radius = {origin: 0}
    queue = deque([origin])
    while queue:
        u = queue.popleft()
        for v in chart[u][0]:
            if v in chart and v not in radius:
                radius[v] = radius[u] + 1
                queue.append(v)
    return radius


def trace(chart, sink, src, raw):
    books = {int(u): deque(bytes.fromhex(w)) for u, w in raw.items()}
    route = [src]
    u = src
    while books.get(u):
        slot = books[u].popleft()
        assert slot < 3
        v = chart[u][0][slot]
        if v != sink:
            receipt = books[v].popleft()
            assert 3 <= receipt < 6 and chart[v][1][receipt - 3] == u
        route.append(v)
        u = v
    assert all(not w for w in books.values())
    return route


def job(chart, sink, u, report):
    cost, raw = report
    assert cost in (1, 2) and len(trace(chart, sink, u, raw)) == 2
    return cost


def approach(route):
    return route[: route.index(CENTER) + 1] if CENTER in route else route


def evaluate():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    chart = {int(u): v for u, v in data["chart"].items()}
    sink = data["sink"]
    r = ranges(chart, CENTER)
    expected = {u for u, d in r.items() if 2 <= d <= 4 and u != CATCH}
    totals = Counter()
    by_radius = Counter()
    examples = {}
    assert set(data["seeds"]) == set(map(str, range(1477, 1481)))
    for seed, panel in data["seeds"].items():
        prep = panel["prep"]
        pulse = trace(chart, sink, CENTER, prep["pulse"]["credits"])
        pulse_issues = Counter(pulse[:-1])
        for arm, p in prep.items():
            emitted = trace(chart, sink, CENTER, p["credits"])
            assert (len(emitted) > 1) == (arm == "pulse")
            assert job(chart, sink, CENTER, p["center"]) == (
                2 if arm in ("dark", "late") else 1
            )
            base = 1 if emitted[-1] == CATCH else 2
            assert job(chart, sink, CATCH, p["catcher"]) == base
        assert set(map(int, panel["rows"])) == expected
        for src, row in panel["rows"].items():
            src = int(src)
            paths, costs = {}, {}
            for arm, b in row.items():
                path = trace(chart, sink, src, b["first"])
                assert path[-1] in (CENTER, CATCH, sink)
                if b["rest"]:
                    assert arm == "late" and path[-1] == CENTER
                    path += trace(chart, sink, CENTER, b["rest"])[1:]
                paths[arm] = path
                costs[arm] = job(chart, sink, CATCH, b["catcher"])
                prepaid = arm == "pulse" and pulse[-1] == CATCH
                assert costs[arm] == 2 - int(prepaid or path[-1] == CATCH)

            early, dark, active = (paths[k] for k in ("early", "dark", "pulse"))
            assert paths["late"] == early and costs["late"] == costs["early"]
            assert approach(early) == dark
            for arm, route in paths.items():
                v = route[1]
                sense = "collector" if v == sink else "in" if r[v] < r[src] else "out"
                assert v == sink or abs(r[v] - r[src]) == 1
                by_radius[arm, r[src], sense] += 1
            reached = dark[-1] == CENTER
            totals["starts"] += 1
            totals["starts " + str(r[src])] += 1
            totals["reach"] += reached
            totals["from centre to catcher"] += reached and early[-1] == CATCH
            totals["quiet prefix tickets"] += len(dark) - 1
            totals["changed first payee"] += active[1] != early[1]
            # Forecast the first departure changed by the earlier central pulse.
            # Use the quiet path and the earlier pulse only. A filled catcher
            # can extend an otherwise unchanged prefix after its original endpoint.
            forecast = None
            for j, (u, v) in enumerate(zip(dark, dark[1:]), 1):
                doors = chart[u][0]
                predicted = doors[(doors.index(v) + pulse_issues[u]) % 3]
                if predicted != v:
                    forecast = (j, predicted)
                    break
            if forecast is None:
                assert active[: len(dark)] == dark
            else:
                j, expected_payee = forecast
                assert active[:j] == dark[:j] and active[j] == expected_payee
                totals["predicted changed approaches"] += 1
            if early[1] != sink and active[1] != sink:
                first_delta = r[active[1]] - r[early[1]]
                assert first_delta in (-2, 0, 2)
                if first_delta:
                    totals["changed first radial step"] += 1
                    sense = "more inward" if first_delta < 0 else "more outward"
                    totals[sense] += 1
                    if seed == "1477" and r[src] == 4:
                        examples.setdefault(
                            sense, (src, early[1], active[1], pulse_issues[src])
                        )
            else:
                totals["first comparison includes a collector"] += 1
            if reached and early[-1] == CATCH:
                examples.setdefault(
                    "first discount", (seed, src, len(dark) - 1, len(early) - 1)
                )
    odds = {}
    for radius in (2, 3, 4):

        def bins(arm):
            return tuple(by_radius[arm, radius, k] for k in ("in", "out", "collector"))

        reference = bins("dark")
        assert bins("early") == bins("late") == reference
        actual = bins("pulse")
        odds[radius] = (
            reference,
            actual,
            Fraction(actual[0] * reference[1], actual[1] * reference[0]),
        )
    assert totals["starts"] == 104 and totals["quiet prefix tickets"] == 5022
    assert totals["reach"] == 47 and totals["from centre to catcher"] == 29
    assert (
        totals["predicted changed approaches"] == 94
        and totals["changed first payee"] == 43
    )
    assert (totals["more inward"], totals["more outward"]) == (9, 18)
    assert examples["first discount"] == ("1477", 148, 31, 227)
    assert [str(values[2]) for values in odds.values()] == ["49/85", "19/34", "24/25"]
    return dict(totals), examples, odds


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    print(evaluate())
