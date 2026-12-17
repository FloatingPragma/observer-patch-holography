"""Withhold a whole opening column, including its supplier and every projected point."""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json

import numpy as np

from ....openwave.row_04 import field_sites, pair_sites
from ..receivers import assess, glue, stream


@lru_cache(maxsize=1)
def calibration():
    pair, d, _ = stream.inputs()
    names = stream.PANEL
    adjacent = tuple({j: pair[a, b][1] for j, b in enumerate(names) if d[i, j] == 1}
                     for i, a in enumerate(names))
    return d, adjacent


def record(raw):
    row = assess.record(np.frombuffer(bytes.fromhex(raw), stream.ROW)[0])
    return np.array([row["versions"], row["ports"]]).T


def registered():
    """Only the fixed cohort and its path order cross the registration boundary."""
    data = pair_sites.read()
    rows = {r[0]: record(r[6]) for r in data["rows"]}
    pairs = [np.stack([rows[k] for k in group]) for group in data["homes"]]
    paths = []
    raw = field_sites.FILE.read_bytes()
    if sha256(raw).hexdigest() != "bb3841f1140ba8716c9a9c11f859d34520c817075dc7b9c9cbe4a4543ca05f63":
        raise ValueError("Check path registrations")
    other = json.loads(raw)
    views = field_sites.receipts(other)
    path_keys = []
    for case in other["cases"]:
        keys = case["keys"]
        graph = {k: [j for j in case["peers"][t] if j in keys]
                 for t, k in enumerate(keys)}
        order = [next(k for k in keys if len(graph[k]) == 1)]
        while len(order) < len(keys):
            j, = (x for x in graph[order[-1]] if x not in order)
            order.append(j)
        paths.append(np.stack([record(views[k][-1]) for k in order]))
        path_keys.extend(order)
    return (pairs, [k for pair in data["homes"] for k in pair]), (paths, path_keys)


def suppliers(t, i):
    """Eligible ingress slots given only the panel links, their reports and priority."""
    _, neighbours = calibration()
    leaders = [slot for j, slot in neighbours[i].items() if t[j] == t[i]-1]
    used = set(neighbours[i].values())
    # An unobserved neighbour may have furnished the first report before a named one.
    slots = set(range(min(leaders, default=3)))-used
    if leaders:
        slots.add(min(leaders))
    return slots


def options(six, missing):
    """No seventh time, slot, identifier, load, or precomputed coordinates."""
    if missing not in range(7) or six.shape != (6, 2):
        raise ValueError("Require one masked receiver and six reports")
    distances, _ = calibration()
    visible = np.delete(np.arange(7), missing)
    t = np.zeros(7, dtype=int)
    t[visible] = six[:, 0]
    lo = int(max(abs(six[:, 0]-distances[missing, visible])))
    hi = int(min(six[:, 0]+distances[missing, visible]))
    allowed = []
    for value in range(max(1, lo), hi+1):
        t[missing] = value
        # The registered chart family has unit, odd differences on every panel edge.
        if any(abs(t[i]-t[j]) != 1 for i, j in ((0, 1), (0, 2), (0, 3), (4, 5), (4, 6))):
            continue
        if any(s not in suppliers(t, i) for i, s in zip(visible, six[:, 1], strict=True)):
            continue
        for slot in sorted(suppliers(t, missing)):
            allowed.append((value, slot))
    return hi == lo, allowed


def predict(block, missing):
    """Propagate the unit contact bound along each history of adjacent origins."""
    if block.ndim != 3 or block.shape[1:] != (6, 2):
        raise ValueError("Wrong masked block")
    basic, menus = zip(*(options(row, missing) for row in block))
    menus = list(menus)
    for direction in (1, -1):
        for i in list(range(len(menus)))[::direction][1:]:
            prev = menus[i-direction]
            menus[i] = [(v, s) for v, s in menus[i] if any(abs(v-u) <= 1 for u, _ in prev)]
    if not all(menus):
        raise ValueError("No compatible delivery")
    return basic, menus


def projections(counts, who):
    """The placement follows from a proposed seven-tuple, without supplier labels."""
    c, a0, a1, a2, b, m, p = counts.T
    lead = [(c+1-a)//2 for a in (a0, a1, a2)]
    sign = 1+b-m+(1+b-p)//2
    x = glue.chart(c, b, lead, sign)
    wide = glue.wide(x, c, b, lead, sign, 1674)
    shifted = glue.ORIGINS.copy()
    shifted[4:, 2] -= 1670
    views = []
    for point, anchors in ((x, glue.ORIGINS), (wide, shifted)):
        delta = point.T-anchors[who]
        for axis in (1, 2):
            views.append(delta[:, 1:]-delta[:, :1]*[1, axis, 1])
    return np.array(views)


def fold(blocks, who):
    totals = Counter()
    unique = []
    for block in blocks:
        visible = np.delete(block, who, axis=1)
        baseline, predicted = predict(visible, who)
        single = []
        for obvious, menu in zip(baseline, predicted, strict=True):
            values = {t for t, _ in menu}
            totals["triangle"] += int(obvious)
            totals["unique"] += int(len(values) == 1)
            totals["slot_and_count"] += int(len(menu) == 1)
            single.append(next(iter(values)) if len(values) == 1 else -1)
        # Score only after all predictions for this component have been made.
        if any(tuple(row[who]) not in menu for row, menu in zip(block, predicted, strict=True)):
            raise ArithmeticError("Excluded a true delivery")
        unique.append(np.array(single))
    records = np.concatenate(blocks)
    estimated = np.concatenate(unique)
    keep = estimated >= 0
    times = records[:, :, 0]
    rebuilt = np.insert(np.delete(times, who, axis=1), who, estimated, axis=1)
    if not np.array_equal(rebuilt[keep], times[keep]):
        raise ArithmeticError("A unique forecast failed")
    views = projections(rebuilt[keep], who)
    totals["total"] = len(records)
    totals["shift_matches"] = int(sum(estimated == np.roll(times[:, who], 1)))
    totals["complete_components"] = int(sum(min(row) >= 0 for row in unique))
    signatures = np.delete(records, who, axis=1).reshape(len(records), -1)
    totals["distinct_six"] = len(np.unique(signatures, axis=0))
    totals["max_six_multiplicity"] = max(Counter(map(tuple, signatures)).values())
    return dict(totals), keep, views


def report():
    pairs, paths = registered()
    result = {}
    for name, (blocks, keys) in (("pairs", pairs), ("paths", paths)):
        folds = [fold(blocks, i) for i in range(7)]
        # Audit against the Collider reconstruction, which decodes direction from
        # the two actual supplier slots. It runs only after the folds are frozen.
        if name == "pairs":
            _, world = pair_sites.verify(pair_sites.read())
        else:
            world = field_sites.verify(json.loads(field_sites.FILE.read_bytes()))
        for i, (_, keep, views) in enumerate(folds):
            reference = np.array([[v[k] for k in keys] for v in world["views"][i::7]])
            if not np.array_equal(views, reference[:, keep]):
                raise ArithmeticError("Incorrect reconstruction")
        result[name] = [row for row, _, _ in folds]
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
