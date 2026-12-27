"""Two groups read the pair and forecast the last incoming contacts."""

from collections import Counter
from hashlib import sha256
import json
from multiprocessing import Pool
import sys

from . import chart
from .. import law, order, panels, reader


def read(near, books):
    """Read each addressee's actual incoming word. Never read a forwarded opening."""
    edges = reader.wiring(near)
    frames = []
    for r in range(1, 13):
        arrivals = []
        for h, row in enumerate(edges):
            for i, (word, (_, slot)) in enumerate(zip(books[h][r][1], row, strict=True)):
                if reader.labels(word)[slot] < 0:
                    arrivals.append(3*h+i)
        frames.append(tuple(arrivals))
    return tuple(frames)


def batch(kernel, rule, near, schedule, pool):
    edges = chart.links(near)
    args = [(seed, marks) for seed, marks, _ in schedule]
    digest, start, signs = sha256(), sha256(), sha256()
    observed = []
    for (seed, _, first), (line, data) in zip(
            schedule, order.verified(kernel, rule, args, pool), strict=True):
        digest.update(line)
        if data["near"] != near or any(len(book) != 13 for book in data["books"]):
            raise ValueError("Different chart or coverage")
        for book in data["books"]:
            start.update(bytes(book[0][0]))
        frames = read(near, data["books"])
        if frames != chart.track(edges, first, rule == "fixed"):
            raise ValueError(f"Different arrivals for {seed=} {rule=}")
        for row in frames:
            signs.update(bytes([len(row), *row]))
        observed.append(frames)
    return observed, dict(rule=rule, count=len(observed), books=digest.hexdigest(),
                          openings=start.hexdigest(), arrivals=signs.hexdigest(),
                          examples=[observed[j] for j in (0, 11, 12, 13)])


def forecasts(tables, groups, width, observed, fixed, disclose):
    scores = [Counter() for _ in range(3)]
    for i, history in enumerate(observed):
        truth = history[0], fixed, history[-1]
        success = []
        for table, group in zip(tables, groups, strict=True):
            view = chart.mask(history[:width], group)
            alternatives = chart.verdict(table, view, fixed if disclose else None)
            if any(x not in options for x, options in zip(truth, alternatives, strict=True)):
                raise ValueError("Forecast rules exclude the release")
            success.append([len(values) == 1 for values in alternatives])
        for subset in ([0, 1] if i % 14 == 0 else [0] if i % 14 < 11 else [2]):
            row = scores[subset]
            row["count"] += 1
            for key, a, b in zip(("preparation", "rule", "last"), *success, strict=True):
                if disclose and key == "rule":
                    continue
                row[f"{key}_A"] += a
                row[f"{key}_B"] += b
                row[f"{key}_both"] += a and b
    return [dict(row) for row in scores]


def experiment(kernel):
    near = law.network.levels()[1][0].across.tolist()
    schedule = list(chart.schedule(near, order.charts(near)))
    if len(schedule) != 840:
        raise ValueError("Expected 60 images")
    edges = chart.links(near)
    groups = tuple(map(frozenset, panels.groups(len(near))))
    runs = []
    with Pool(4) as pool:
        for rule in ("scatter", "routed", "fixed"):
            runs.append(batch(kernel, rule, near, schedule, pool))
    if runs[0][0] != runs[1][0] or len({row["openings"] for _, row in runs}) != 1:
        raise ValueError("Shared sign trajectory or opening changed")
    scores = []
    for width, tables in chart.windows(edges, groups):
        for fixed, (observed, _) in zip((False, True), (runs[0], runs[2]), strict=True):
            scores.append(dict(width=width, fixed=fixed, **{
                key: forecasts(tables, groups, width, observed, fixed, disclose)
                for key, disclose in (("known", True), ("either", False))}))
    return dict(periods=chart.periods(edges), releases=[row for _, row in runs], scores=scores)


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), separators=(",", ":")))
