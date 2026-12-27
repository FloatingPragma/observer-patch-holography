"""Identify the launch and predict the suffix on products alone."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

from .. import law, panels
from ..motion.chart import links, mask


def distances(near, start):
    distance = {start: 0}
    queue = [start]
    for h in queue:
        for j in near[h]:
            if j not in distance:
                queue.append(j)
                distance[j] = distance[h]+1
    return distance


def path(edges, first, tag):
    """0 denotes an always positive turn, +/-1 an alternating one."""
    result = [(first,)]
    for _ in range(11):
        h, k = divmod(result[-1][0], 3)
        result.append((edges[3*h+(k+(tag or 1)) % 3],))
        tag = -tag
    return tuple(result)


def candidates(edges, groups):
    tables = [{}, {}]
    for first in range(len(edges)):
        for tag in (-1, 1, 0):
            prediction = path(edges, first, tag)
            for table, group in zip(tables, groups, strict=True):
                key = mask(prediction[:6], group)
                table.setdefault(key, []).append((first, tag, prediction[6:]))
    return tables


def decode(table, view):
    """No opening, preparation index or individual tag enters."""
    options = table.get(view)
    if not options:
        raise ValueError("No matching launch")
    return dict(
        alternating={(x, tag) for x, tag, _ in options if tag},
        rule={bool(tag) for _, tag, _ in options},
        suffix={future for _, _, future in options},
    )


def measure(near, groups, tables, row):
    moving = row["rule"] == "alternating"
    scores = Counter()
    coverage = Counter()
    for history in row["paths"]:
        records = tuple(tuple(a for a, _ in frame) for frame in history)
        outputs = [decode(table, mask(records[:6], g))
                   for table, g in zip(tables, groups, strict=True)]
        # Open the withheld first tag and suffix only after the two inversions.
        truth = dict(rule=moving, suffix=records[6:])
        if moving:
            truth["alternating"] = tuple(history[0][0])
        for key, value in truth.items():
            a, b = (answer[key] for answer in outputs)
            if value not in a or value not in b:
                raise ValueError("Detector lost true alternative")
            scores[key+"_A"] += len(a) == 1
            scores[key+"_B"] += len(b) == 1
            scores[key+"_both"] += len(a) == len(b) == 1
        homes = [frame[0]//3 for frame in records]
        d = distances(near, homes[0])
        first_return = next((r for r, h in enumerate(homes[1:], 2) if h == homes[0]), 0)
        coverage[len(set(homes)), first_return, max(map(d.get, homes)), d[homes[9]], d[homes[10]]] += 1
    return dict(scores=dict(scores), coverage=[[*k, v] for k, v in sorted(coverage.items())])


def summarize(rows):
    near = law.network.levels()[1][0].across.tolist()
    groups = tuple(map(frozenset, panels.groups(80)))
    tables = candidates(links(near), groups)
    result = []
    for row in rows:
        digest = sha256(json.dumps(row["paths"], separators=(",", ":")).encode())
        counts = {k: v for k, v in row.items() if k != "paths"}
        counts["arrivals"] = digest.hexdigest()
        counts["example"] = row["paths"][0]
        if len(row["paths"][0][0]) == 1:
            counts.update(measure(near, groups, tables, row))
        else:
            counts["meetings"] = [sum(frame[0][0]//3 == frame[1][0]//3 for frame in column)
                                  for column in zip(*row["paths"], strict=True)]
        result.append(counts)
    return result


if __name__ == "__main__":
    rows = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8-sig"))
    print(json.dumps(summarize(rows), indent=2))
