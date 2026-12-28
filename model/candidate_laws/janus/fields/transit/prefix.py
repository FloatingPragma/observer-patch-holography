"""Compare the predicted first appearance of each page with fresh prefix readings."""
import json
from pathlib import Path
import sys

import numpy as np

from ..geometry import dependencies
from . import balance, experiment, reader, switch


def delivered(tags, receipts, logs):
    """Match every receipt entry by signs alone, then read all collection cuts."""
    panel, width, _ = tags.shape
    n = len(logs)
    if len(receipts) != panel or width != 3*n:
        raise ValueError("Wrong detector panel")
    index = {x.tobytes(): i for i, x in enumerate(tags.transpose(1, 0, 2))}
    if len(index) != width:
        raise ValueError("Tied source tags")
    # Start with the authored pages in each seal and add the actual prefixes.
    seals = [set(range(3*j, 3*j+3)) for j in range(n)]
    chart = [[None]*3 for _ in range(n)]
    for slot, versions in enumerate(zip(*receipts, strict=True)):
        codes = np.array(versions, dtype=tags.dtype).transpose(1, 0, 2)
        keys = [index[code.tobytes()] for code in codes]
        i, k = divmod(keys[-1], 3)
        if keys != list(range(3*i, 3*i+k+1)) or chart[i][k] is not None:
            raise ValueError("Inconsistent prefix")
        chart[i][k] = slot//3
        seals[slot//3].update(keys)
    if any(None in row for row in chart):
        raise ValueError("Missing receipt")
    first = np.full((width, n), -1, dtype=int)
    for j, log in enumerate(logs):
        seen = set()
        for k, batch in enumerate(log):
            pages = set().union(*(seals[i] for i in batch))
            for p in pages-seen:
                first[p, j] = k
            seen.update(pages)
    if np.any(first < 0):
        raise ValueError("Incomplete collections")
    return chart, first


def closure(chart, size):
    """Compute the reflexive dependency order independently from its arrows."""
    total = size*len(chart)
    prior = np.eye(total, dtype=bool)
    for a, b in sorted(dependencies(chart, size), key=lambda ab: ab[1] % size):
        prior[b] |= prior[a]
    return prior.T


def forecast(chart, base=6):
    n = len(chart)
    depth = len(reader.first_arrivals(chart)[0])-1
    cut = switch.predict(chart, depth, base)
    size = cut.shape[1]
    cone = (cut[:, :, :, None] <= np.arange(size)).reshape(n*size, n*size)
    # A reply is already present at its author before collection zero.
    first = np.maximum(0, cut[:, :3]-3).reshape(3*n, n)
    return first, cone


def check(chart, first):
    n = len(chart)
    directed, terms = balance.verify(chart, balance.BALANCES[n])
    reciprocal = balance.ring(chart)
    gaps = []
    for h, k, j, m in directed+reciprocal:
        gaps.append(int(first[3*h+k-1, j])-m)
    if min(gaps) <= 0:
        raise ValueError("An excluded comparison is present")
    return dict(directed=len(directed), terms=terms, reciprocal=len(reciprocal),
                marks_late=gaps)


def replay(root, chart):
    n = len(chart)
    level, start = {20: (0, 51000000), 80: (1, 51100000)}[n]
    first, cone = forecast(chart)
    expected = check(chart, first)
    tags, _, digest, receipts, logs = experiment.release(root, level, start, 32)
    actual, stamp = delivered(tags, receipts, logs)
    if actual != chart or not np.array_equal(first, stamp) or check(actual, stamp) != expected:
        raise ValueError("Missed receipt or page arrival")
    if not np.array_equal(cone, closure(actual, len(logs[0])+3)):
        raise ValueError("Missed event comparison")
    return dict(homes=n, first=start, openings=32, sha256=digest, pages=first.size,
                event_pairs=cone.size, strict=int(cone.sum())-len(cone), **expected)


if __name__ == "__main__":
    for row in Path(__file__).with_name("results.jsonl").read_text().splitlines():
        print(json.dumps(replay(Path(sys.argv[1]), json.loads(row)["chart"])))
