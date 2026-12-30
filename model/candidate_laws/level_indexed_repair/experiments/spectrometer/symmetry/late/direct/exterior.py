"""Reconstruct arrival comparisons without consulting Bea's later book."""

from collections import Counter, defaultdict
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
cold = run_path(str(HERE / "cold.py"))
ARCHIVE = HERE / "exterior.json.gz"


def split(book):
    """Date each contact by the dispatch it belongs to or immediately funds."""
    side = np.frombuffer(book, dtype=np.uint8) & 7
    issue = side < 3
    assert issue[-1] and np.max(side) < 6
    pos = np.arange(len(side), dtype=np.int32)
    last_receipt = np.maximum.accumulate(np.where(issue, -1, pos))
    finish = issue & (np.r_[~issue[1:], True] | ((pos-last_receipt) % 3 == 0))
    group = np.cumsum(finish, dtype=np.int32) - finish
    intake = np.cumsum(~issue & np.r_[True, issue[:-1]], dtype=np.int32)
    return tuple(group[side == i] for i in range(6)), intake[finish]


def component(links):
    """Use only the first two paid coincidences to calibrate a common interval."""
    near = defaultdict(set)
    for (u, v), (left, right) in links.items():
        assert len(left) == len(right) and left[0] == 0 and right[0] in (0, 1)
        if len(left) > 1 and (left[1], right[0], right[1]) == (1, 0, 1):
            near[u].add(v)
            near[v].add(u)
    group = {0}
    queue = [0]
    for u in queue:
        for v in near[u] - group:
            group.add(v)
            queue.append(v)
    return group


def solve(size, left, right, cost):
    """Solve date[right] - date[left] = cost by contracting components."""
    root = np.arange(size, dtype=np.int32)
    value = np.zeros(size, dtype=np.int32)
    while len(left):
        lo, hi = root[left], root[right]
        delta = cost + value[left] - value[right]
        same = lo == hi
        assert not delta[same].any(), "Inconsistent comparison circuit"
        if same.all():
            break
        left, right, cost = lo[~same], hi[~same], delta[~same]
        # At most one parent per higher root. Recheck all equations next pass.
        lower = np.minimum(left, right)
        higher = np.maximum(left, right)
        root[higher] = lower
        used = root[higher] == lower
        value[higher[used]] = np.where(left < right, cost, -cost)[used]
        while True:
            up = root[root]
            if np.array_equal(up, root):
                break
            value += value[root]
            root = up
    return root, value


def reconstruct(near, priority, bea, books):
    """Keep local order at the exterior stations, including their receipts."""
    assert bea not in books
    sites = {}
    bases = {}
    size = 1  # Index zero is the common origin of the relative charts.
    for u, book in books.items():
        sites[u], ticks = split(book)
        if u == 0:
            ada = ticks
        bases[u] = size
        size += len(ticks)
    assert size < 2**30
    links = {}
    for u in sites:
        for k, v in enumerate(near[u]):
            if v in sites:
                slot = priority[v].index(u)
                links[u, v] = sites[u][k], sites[v][slot+3]
    eligible = component(links)
    # First contacts at Bea are the enrollment. Her later entries stay hidden.
    senders = sorted(near[bea])
    assert len(set(senders)) == 3 and senders[0] == 0 and set(senders) <= eligible
    origins = np.array([bases[u] for u in eligible], dtype=np.int32)
    x = [np.zeros_like(origins)]
    y = [origins]
    shifts = [np.zeros_like(origins)]
    for (u, v), (a, b) in links.items():
        if u in eligible and v in eligible:
            x.append(bases[u]+a)
            y.append(bases[v]+b)
            shifts.append(np.full_like(a, b[0]))
    root, value = solve(size, np.concatenate(x), np.concatenate(y), np.concatenate(shifts))
    labels = {}
    for u in senders:
        group = sites[u][near[u].index(bea)]
        ix = group + bases[u]
        labels[u] = (root[ix].tolist(), value[ix].tolist())
        if u == 0:
            own = ada[group].tolist()
    return len(eligible), labels, own


def predict(labels):
    """Count distinct arrival groups strictly inside each covered interval."""
    by_root = defaultdict(lambda: defaultdict(list))
    for u, (groups, dates) in labels.items():
        for i, (g, t) in enumerate(zip(groups, dates, strict=True)):
            by_root[g][u].append((i, t))
    known = {}
    for family in by_root.values():
        if 0 not in family:
            continue
        for (i, start), (j, end) in zip(family[0], family[0][1:]):
            if j != i+1:
                continue
            assert end > start
            inside = set()
            for u, (groups, dates) in labels.items():
                if u == 0:
                    continue
                rows = family[u]
                # A missing occurrence is outside if bounded by the ordered book.
                before = max((k for k, t in rows if t <= start), default=-1)
                after = min((k for k, t in rows if t >= end), default=len(groups))
                if any(groups[k] != labels[0][0][i] for k in range(before+1, after)):
                    break
                inside.update(dates[before+1:after])
            else:
                known[i] = 1 + len(inside)
    return known


def score(a, labels, own, known, hidden):
    """Only now open the recipient's entries to test the predictions."""
    groups, ticks = split(hidden)
    actual = {}
    for u in labels:
        slot = list(a.priority[a.bea]).index(u)
        actual[u] = ticks[groups[slot+3]].tolist()
        assert actual[u][0] == 1
    # Order and coincidences within each connected component, in linear space.
    checks = defaultdict(dict)
    paired = Counter()
    for u, (parts, dates) in labels.items():
        for g, t, measured in zip(parts, dates, actual[u], strict=True):
            assert checks[g].setdefault(t, measured) == measured
            paired[g, u] += 1
    for table in checks.values():
        values = [table[t] for t in sorted(table)]
        assert all(y > x for x, y in zip(values, values[1:]))
    n = sum(paired[g, u]*paired[g, v] for g in checks for u in labels for v in labels if u < v)
    total = sum(len(actual[u])*len(actual[v]) for u in labels for v in labels if u < v)
    assert all(actual[0][i+1]-actual[0][i] == value for i, value in known.items())
    trials = [i for i in range(len(own)-1) if own[i] > 0]
    gaps = [i for i in trials if own[i+1]-own[i] != actual[0][i+1]-actual[0][i]]
    return [total, n, len(trials), sum(i in known for i in trials),
            len(gaps), sum(i in known for i in gaps)]


def compare(trial, panel):
    level, seed, priority = trial
    a = cold["reader"]["prepare"](level, reverse_priority=priority)
    exterior = {u: b for u, b in panel.items() if u != a.bea}
    count, labels, own = reconstruct(a.near.tolist(), a.priority.tolist(), a.bea, exterior)
    interval = predict(labels)
    result = score(a, labels, own, interval, panel[a.bea])
    return [count, *result]

def replay(trial):
    level, seed, priority = trial
    prepare, settlement, _, _ = cold["cap"]["cap"]["library"]()
    a = prepare(level, seed=seed, reverse_priority=priority)
    bank = settlement(a).advance()
    assert bank.settled
    panel = {int(u): bank.words(u).tobytes() for u in np.flatnonzero(a.active)}
    return bank.fingerprint(), panel


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    for trial in cold["TRIALS"]:
        if trial[0] > 1:
            break
        digest, books = replay(trial)
        print(trial, compare(trial, books), flush=True)
