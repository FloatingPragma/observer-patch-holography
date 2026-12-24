"""Infer the shell field and compare conjugate probes from public detector records."""

import argparse
from collections import deque
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if __package__:
    from .. import replay as parent
    from . import transport
else:
    sys.path.insert(0, str(HERE.parent))
    import replay as parent

    sys.path.insert(0, str(HERE))
    import transport

cal = parent.cal


def distance(neighbours, centres):
    depths = dict.fromkeys(centres, 0)
    pending = deque(centres)
    while pending:
        a = pending.popleft()
        for b in neighbours[a]:
            if b not in depths:
                depths[b] = depths[a] + 1
                pending.append(b)
    assert len(depths) == len(neighbours)
    return depths


def clock_map(board, k, n, clock):
    size = board["ports"]
    x, w = board["edge"]
    edges = board["seams"]
    neighbours = [set() for _ in range(size)]
    for a, b in edges:
        assert 0 <= a < size and 0 <= b < size and a != b and b not in neighbours[a]
        neighbours[a].add(b)
        neighbours[b].add(a)
    assert all(len(v) in (5, 6) for v in neighbours) and w in neighbours[x]
    assert len(neighbours[x]) == 5 and len(neighbours[w]) == 6
    depths = distance(neighbours, (x, w))
    admitted = [p for p in range(size) if p != w]
    tested = [(a, b) for a, b in edges if w not in (a, b)]
    settings = ("blank", "ordinary", "linked/dense", "linked/sparse")
    assert set(board["sources"]) == set(settings)
    for setting, source in board["sources"].items():
        parent.check_assignment(source["stock"], setting, n)
        if "/" in setting:
            assert len(source["delays"]) == 9
            assert [sum(v) for v in source["stock"]] == list(
                map(sum, zip(*source["delays"], strict=True))
            )

    def freq(regime):
        return sum(board["sources"]["linked/" + regime]["stock"][3]) / n

    d = freq("sparse") - freq("dense")
    derr = 2 * cal.radius(n)
    assert abs(d - 51 / 1024) <= derr
    gain = 4 * k - 0.25
    out = {}
    assert set(board["readings"]) == {"quiet", "blank"}
    for background, runs in board["readings"].items():
        assert set(runs) == set(settings)
        assert all(len(rows) == size - 1 for rows in runs.values())
        fields = {}
        for q in (0, 2):
            ordinary, linked = {}, {}
            for i, p in enumerate(admitted):
                reads = {}
                for setting, rows in runs.items():
                    assert len(rows[i]) == 3
                    m, u = parent.energy(rows[i][q], n, k, clock)
                    base, v = parent.energy(rows[i][1], n, k, clock)
                    reads[setting] = (6 * (m - base), 6 * (u + v))
                private = (
                    (6 - len(neighbours[p])) * k * (q * q - 1)
                    if background == "blank"
                    else 0
                )
                parent.includes(
                    reads["blank"], len(neighbours[p]) * (k + 0.5) + private
                )
                ordinary[p] = parent.sub(reads["ordinary"], reads["blank"])
                linked[p] = parent.sub(reads["linked/sparse"], reads["linked/dense"])
                parent.includes(ordinary[p], -0.75 * int(p in neighbours[w]))
                parent.includes(linked[p], -51 / 1024 * gain * int(p == x))
                sign = int(p == x)
                assert (
                    abs(linked[p][0] + sign * d * gain)
                    <= linked[p][1] + sign * derr * gain
                )
            comparisons = {}
            for name, measured in (("ordinary", ordinary), ("overlap", linked)):
                exact = {
                    p: -0.75 * int(p in neighbours[w])
                    if name == "ordinary"
                    else -51 / 1024 * gain * int(p == x)
                    for p in admitted
                }
                outside = 1 if name == "overlap" else 2
                largest_zero = 0.0
                shell = []
                for a, b in tested:
                    v = parent.sub(measured[b], measured[a])
                    parent.includes(v, exact[b] - exact[a])
                    if depths[a] >= outside and depths[b] >= outside:
                        largest_zero = max(largest_zero, abs(v[0]) + v[1])
                for r in range(max(depths.values())):
                    cut = [
                        (a, b) if depths[a] < depths[b] else (b, a)
                        for a, b in tested
                        if min(depths[a], depths[b]) == r
                        and max(depths[a], depths[b]) == r + 1
                    ]
                    if not cut:
                        continue
                    total = sum(exact[b] - exact[a] for a, b in cut)
                    vals = [parent.sub(measured[b], measured[a]) for a, b in cut]
                    estimate = (sum(t[0] for t in vals), sum(t[1] for t in vals))
                    bounds = parent.includes(estimate, total)
                    if r >= outside:
                        assert total == 0
                    shell.append(
                        dict(
                            radius=r,
                            edges=len(cut),
                            exact_sum=total,
                            recorded_sum=bounds,
                        )
                    )
                comparisons[name] = dict(
                    inner_clock=parent.interval(measured[x]),
                    resolvable_exterior_edge_bound=largest_zero,
                    shells=shell,
                    exterior_begins_at_radius=outside,
                )
            fields[str(q - 1)] = comparisons
        out[background] = fields
    return dict(
        ports=size,
        admitted_ports=len(admitted),
        admitted_edges=len(tested),
        source_surplus=parent.interval((d, derr)),
        field=out,
    )


def conjugate_readers(raw):
    # Opposite prepared ordinary stock exchanges sign under conjugation too.
    comparisons = 0
    max_probability_difference = 0
    for arms in raw["boards"].values():
        for signs in arms.values():
            for mode, settings in signs["-1"].items():
                for name, frames in settings.items():
                    paired = {"ordinary+": "ordinary-", "ordinary-": "ordinary+"}.get(
                        name, name
                    )
                    for first, second in zip(
                        frames, signs["1"][mode][paired], strict=True
                    ):
                        for bit, row in enumerate(first["source"]):
                            for col, n in enumerate(row):
                                m = second["source"][bit][2 - col]
                                assert (n == 0) == (m == 0)
                                if n:
                                    a = first["arrived"][bit][col] / n
                                    b = second["arrived"][bit][2 - col] / m
                                    residual = abs(a - b)
                                    assert (
                                        residual
                                        <= cal.radius(n) + cal.radius(m) + 2e-10
                                    )
                                    max_probability_difference = max(
                                        max_probability_difference, residual
                                    )
                                    comparisons += 1
    return dict(
        compared_populated_strata=comparisons,
        maximum_absolute_frequency_difference=max_probability_difference,
    )


def closed_population_lensing(table):
    sky = parent.astronomy.compare(table)
    cases = {}
    for name, sample in sky["cases"].items():
        rejected = [
            [v["radius_kpc"], v["bin"]]
            for v in sample["rows"]
            if v["minimum_total_in_ordinary_budgets"] > 1
        ]
        cases[name] = dict(
            compared=len(sample["rows"]),
            above_visible_budget=rejected,
            at_291_kpc=[
                v["minimum_total_in_ordinary_budgets"] for v in sample["at_291"]
            ],
        )
    return dict(
        table_sha256=sky["table_sha256"],
        ordinary_source_flux=1,
        extra_flux_per_enclosed_rerouting=0,
        cases=cases,
    )


def run(table=None):
    data = {}
    digests = {}
    for name in ("clocks", "flights", "passages", "calibrations"):
        raw = (HERE / (name + ".json")).read_bytes()
        data[name] = json.loads(raw)
        digests[name] = sha256(raw).hexdigest()
    record = data["clocks"]
    assert (
        record["seed"] == 69134021
        and record["starts"] == 2**46
        and record["clock_starts"] == 2**54
    )
    times = record["times"]
    assert times == [2 * math.pi * j / 64 for j in range(64)]
    timing = cal.clock_error(record["clocks"], times, record["clock_starts"])
    names = {"20_8", "80_8", "20_7"}
    assert set(record["boards"]) == set(data["flights"]["boards"]) == names
    charts = {}
    for name, board in record["boards"].items():
        owners, k = map(int, name.split("_"))
        assert board["ports"] == 12 * owners
        charts[name] = clock_map(board, k, record["starts"], timing)
    flights = data["flights"]
    assert (
        flights["seed"] == 69134103
        and flights["private_preparation"] == "native zero-contrast writes"
    )
    agree = conjugate_readers(flights)
    values = parent.localized_flights(flights, check_blank_reference=False)
    for directions in values["boards"].values():
        for s in ("-1", "1"):
            outside = directions["outside"][s]["0.125"]
            shared = directions["shared"][s]["0.125"]
            assert min(outside["linked"]) > 0 and min(shared["linked"]) > 0
            assert (
                max(outside["response_over_ordinary"])
                < 0
                < min(shared["response_over_ordinary"])
            )
    passages = transport.reduce_passages(
        record, data["passages"], data["calibrations"], cal, parent.check_assignment
    )
    return dict(
        sha256=digests,
        simultaneous_coverage_lower=1 - cal.ALPHA,
        source_clock_error=timing,
        charts=charts,
        conjugate_frequencies=agree,
        localized_release=values,
        first_passage=passages,
        lensing=closed_population_lensing(table or parent.astronomy.find_table()),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--table", type=Path)
    opts = p.parse_args()
    result = run(opts.table)
    path = HERE / "analysis.json"
    if opts.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(path.read_bytes()) == result
    print(
        "Verified the complete clock map, shell fluxes, conjugate arrivals and ordinary controls."
    )
