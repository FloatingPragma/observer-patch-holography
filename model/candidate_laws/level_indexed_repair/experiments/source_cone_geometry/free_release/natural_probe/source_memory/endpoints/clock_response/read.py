"""Predict counts before unsealing the clock books. All comparisons are exact."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "instrument.py"))
DOORS = run_path(str(LAB["SOURCE"] / "read.py"))["survey"]
OPS = bytes(i % 8 for i in range(256))


def counts(pages, h):
    page = bytes.fromhex(pages.get(str(h), "")).translate(OPS)
    assert all(i < 6 for i in page)
    return tuple(page.count(i) for i in range(6))


def certificate(chart, sink, y, source):
    scale, column = source
    assert scale > 0
    u = dict(zip(sorted(chart), column, strict=True))
    u[sink] = 0
    residual = {}
    for h, (destinations, _) in chart.items():
        assert all(v == sink or h in chart[v][0] for v in destinations)
        average = u[h] - scale * (h == y)
        residual[h] = [u[v] - average for v in destinations]
        assert sum(residual[h]) == 0
    assert min(column) > 0 and u[y] >= scale
    bound = sum(max(map(abs, v)) for v in residual.values())
    return u, scale, residual, bound


def remainder(residual, before, after):
    correction = 0
    for h, start in before.items():
        length = (after[h] - start) % 3
        correction += sum(residual[h][(start + j) % 3] for j in range(length))
    return correction


def recovered_ticks(model, y, p, dose, target, filled, before, after):
    u, scale, residual, _ = model
    correction = remainder(residual, before, after)
    issue = dose * u[p] - filled * u[target] + correction
    credit = issue - (dose * (p == y) - filled * (target == y)) * scale
    assert issue % scale == credit % scale == 0
    return issue // scale, credit // scale


def positive_gram(sites, u):
    anchor, *ends = sites
    gram = [
        [(u[i][j] - u[anchor][j] - u[i][anchor] + u[anchor][anchor]) / 3 for j in ends]
        for i in ends
    ]
    pivots = []
    while gram:
        pivot = gram[0][0]
        assert pivot > 0
        pivots.append(pivot)
        gram = [
            [gram[i][j] - gram[i][0] * gram[0][j] / pivot for j in range(1, len(gram))]
            for i in range(1, len(gram))
        ]
    return pivots


def span(model, y, p, target, n):
    u, scale, _, bound = model
    centre = n * (u[p] - scale * (y == p))
    return (
        Q(centre - bound - (u[target] - scale * (target == y)), scale),
        Q(centre + bound, scale),
    )


def train_test(level, model, sites):
    a, b, d, z = sites[:4]
    budget = {1: 6144, 2: 768}[level]

    def bands(n):
        out = {}
        for p in (a, b):
            lo, hi = span(model[d], d, p, d, n)
            low, high = span(model[z], z, p, d, n)
            assert low > 0
            out[p] = lo / high, hi / low
        return out

    for n in (384 * 2**k for k in range(5) if 384 * 2**k <= budget):
        intervals = bands(n)
        separated = max(lo for lo, _ in intervals.values()) > min(
            hi for _, hi in intervals.values()
        )
        assert separated == (n == budget)
    seen = {p: [] for p in (a, b)}
    for item in LAB["load"](HERE / "train.json.gz")[str(level)]:
        assert len(item["pulses"]) * 384 == budget
        ticks = {
            y: sum(sum(counts(pulse, y)[3:]) for pulse in item["pulses"])
            for y in (d, z)
        }
        ratio = Q(ticks[d], ticks[z])
        allowed = [p for p, (lo, hi) in intervals.items() if lo <= ratio <= hi]
        assert allowed == [item["buyer"]]
        seen[allowed[0]].append(ratio)
    assert all(len(vals) == 4 for vals in seen.values())
    print(
        "continuing train",
        budget,
        [(p, float(min(v)), float(max(v))) for p, v in seen.items()],
    )


def inverse_test(level, chart, sink, model, sites):
    target = sites[2]
    cases = LAB["load"](HERE / "sealed.json.gz")[str(level)]
    assert len(cases) == 4
    for case in cases:
        before, after = (DOORS(case[key], chart, sink) for key in ("before", "after"))
        filled = int(bool(case["bids"][1])) - int(bool(case["bids"][0]))
        scores = {}
        for y in sites:
            u, scale, rotations, _ = model[y]
            received = sum(counts(case["pages"], y)[3:])
            scores[y] = (
                scale * received
                - remainder(rotations, before, after)
                + filled * (u[target] - scale * (target == y))
            )
        candidates = []
        for readers in (
            (sites[2],),
            (sites[3],),
            (sites[1],),
            (sites[2], sites[3]),
            sites,
        ):
            possible = set()
            for h in chart:
                amounts = set()
                for y in readers:
                    u, scale, _, _ = model[y]
                    response = u[h] - scale * (h == y)
                    assert response > 0
                    amounts.add(Q(scores[y], response))
                if len(amounts) == 1:
                    amount = amounts.pop()
                    if amount.denominator == 1 and amount > 0:
                        possible.add((h, int(amount)))
            candidates.append(possible)
        actual = tuple(case["answer"])
        assert (
            candidates[0] == candidates[1] == candidates[3] == candidates[4] == {actual}
        )
        assert actual in candidates[2]
        print(
            "inverse",
            level,
            actual,
            "eligible pairs at individual monitors",
            *[len(c) for c in candidates[:3]],
        )


def analyze(level):
    row, chart, sites = LAB["panel"](level)
    connected = {row["sink"]}
    while True:
        more = connected | {
            h for h, (dest, _) in chart.items() if any(v in connected for v in dest)
        }
        if more == connected:
            break
        connected = more
    assert set(chart) | {row["sink"]} == connected
    assert all(
        chart[v][0].count(h) == dest.count(v)
        for h, (dest, _) in chart.items()
        for v in dest
        if v in chart
    )
    donor, other, d, near, _, _, _ = sites
    cal = LAB["load"](HERE / "columns.json.gz")[str(level)]
    model = {y: certificate(chart, row["sink"], y, cal[str(y)]) for y in sites}
    u = {y: {p: Q(col[0][p], col[1]) for p in sites} for y, col in model.items()}
    assert all(u[p][y] == u[y][p] for p, y in combinations(sites, 2))
    assert len(positive_gram(sites, u)) == 6
    train_test(level, model, sites)
    inverse_test(level, chart, row["sink"], model, sites)
    buys = {}
    actual_ratios = {}
    source_deltas = {}
    exact = verified_ports = 0
    for file in ("books.json.gz", "held.json.gz"):
        data = LAB["load"](HERE / file)[str(level)]
        opening = data["opening"]
        assert set(opening) == {"blank", "direct"} | {
            f"{h}/{n}" for h in sites[:2] for n in (1, 2, 3)
        }
        doses = (384,) if file == "held.json.gz" else (24, 192)
        assert set(data["shots"]) == {f"{h}/{n}" for h in sites for n in doses}
        turns = {
            key: DOORS(spec["survey"], chart, row["sink"])
            for key, spec in opening.items()
        }
        for key, jobs in data["shots"].items():
            p, n = map(int, key.split("/"))
            assert jobs.keys() == opening.keys()
            for source, job in jobs.items():
                spec = opening[source]
                filled = int(bool(job["bid"])) - int(bool(spec["bid"]))
                assert filled in (0, 1)
                prediction = {}
                if "survey" in job:
                    after = DOORS(job["survey"], chart, row["sink"])
                    for y in sites:
                        prediction[y] = recovered_ticks(
                            model[y], y, p, n, d, filled, turns[source], after
                        )
                ticks = {}
                for y in sites:
                    log = counts(job["pages"], y)
                    issues, ticks[y] = sum(log[:3]), sum(log[3:])
                    if y in prediction:
                        assert prediction[y] == (issues, ticks[y])
                        exact += 1
                    lo, hi = span(model[y], y, p, d, n)
                    assert lo <= ticks[y] <= hi
                    prior = counts(spec["prior"], y)
                    swapped = counts(job["swapped"], y)
                    blank = counts(jobs["blank"]["pages"], y)
                    assert tuple(a - b for a, b in zip(log, blank)) == tuple(
                        a - b for a, b in zip(swapped, prior)
                    )
                    verified_ports += 6
                    source_deltas[p, n, source, y] = ticks[y] - sum(blank[3:])
                    buys[p, n, source, y] = issues
                if p in (donor, other) and ticks[near]:
                    actual_ratios[p, n, source] = Q(ticks[d], ticks[near])
    assert exact == 112 and verified_ports == 7056
    errors = {}
    for n in (24, 192, 384):
        errors[n] = []
        for src in opening:
            for a, b in combinations(sites, 2):
                observed = Q(
                    buys[a, n, src, a]
                    + buys[b, n, src, b]
                    - buys[b, n, src, a]
                    - buys[a, n, src, b],
                    3 * n,
                )
                predicted = (u[a][a] + u[b][b] - 2 * u[a][b]) / 3
                errors[n].append(abs(observed - predicted))
    print(
        "Level",
        level,
        "target and near detector",
        d,
        near,
        "exact hidden issue/credit pairs",
        exact,
        "source/probe port differences",
        verified_ports,
        "Gram rank 6",
    )
    for p in (donor, other):
        y, z = d, near
        expected = u[y][p] / u[z][p]
        min_d, max_d = span(model[y], y, p, d, 384)
        min_z, max_z = span(model[z], z, p, d, 384)
        assert min_z > 0
        ratios = [v for (h, n, _), v in actual_ratios.items() if (h, n) == (p, 384)]
        assert min_d / max_z <= min(ratios) <= max(ratios) <= max_d / min_z
        print(
            "buyer",
            p,
            "limit",
            float(expected),
            "forecast",
            float(min_d / max_z),
            float(max_d / min_z),
            "held",
            float(min(ratios)),
            float(max(ratios)),
        )
        print(
            "held d-credit shifts", [(k, source_deltas[p, 384, k, d]) for k in opening]
        )
    print(
        "worst squared work-distance errors",
        [round(float(max(errors[n])), 6) for n in errors],
    )
    return actual_ratios, source_deltas, u


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        analyze(level)
