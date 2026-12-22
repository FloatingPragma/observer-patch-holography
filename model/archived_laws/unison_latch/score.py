"""Active pair and controls, conditional thresholds and independent settings."""

from itertools import product
from math import comb, sqrt
import json
import numpy as np

from ..unison_reply import packet, front
from ..unison_clasp import natural
from . import acquire as A, forecast as F, law


def interval(bands):
    """Extrema of a multi-affine expression occur at corners."""
    values = [p * (2 * a - 1) - (1 - p) * (2 * b - 1) for p, a, b in product(*bands)]
    return [min(values), max(values)]


def scan(rows, spec):
    mode = spec[0]
    bounds = [0.0, 1.0]
    for arm in A.arms(spec):
        u, (_, _, h) = rows[arm]
        mid = sum(bounds) / 2
        if u != A.thresholds(mode, mid):
            raise ValueError("unexpected threshold")
        sign = A.branch(mode, h[0, 3:5])
        bounds[int(sign < 0)] = mid
    return bounds


def compare(rows, ctrl, pred):
    panels = {}
    total = np.zeros(2)
    for i, j in product(range(2), repeat=2):
        key = f"{i}{j}"
        bands = {
            mode: scan(rows, (mode, i, j, ctrl)) for mode in ("left", "plus", "minus")
        }
        hits = {
            mode: lo - 1e-9 <= pred[key][mode] <= hi + 1e-9
            for mode, (lo, hi) in bands.items()
        }
        corr = interval(bands.values())
        total += np.array(corr) if key != "11" else -np.array(corr[::-1])
        panels[key] = dict(bands=bands, correlation=corr, hits=hits)
    return dict(settings=panels, chsh=total.tolist())


def fresh(rows):
    counts = np.zeros((2, 2, 2, 2), int)
    for arm in A.singles("test"):
        _, i, j, k, _ = arm
        probe, (_, _, h) = rows[arm]
        if probe is not None or (i, j) != A.choices(k):
            raise ValueError("fresh settings")
        counts[i, j, int(h[0, 3] < 0), int(h[0, 4] < 0)] += 1
    won = sum(
        int(counts[i, j, a, b])
        for i, j, a, b in product(range(2), repeat=4)
        if (a ^ b) == i * j
    )
    n = int(counts.sum())
    tail = sum(comb(n, k) * 3**k for k in range(won, n + 1)) / 4**n
    value = 8 * won / n - 4
    return dict(
        n=n,
        wins=won,
        counts=counts.tolist(),
        chsh=value,
        se=sqrt((16 - value**2) / (n - 1)),
        local_tail=tail,
    )


def follow(record):
    """Independent tracing on all recorded load changes, ignoring sign values."""
    i, t, h = record
    strict = 0
    if i["passes"]:
        w = front._words(i)
        for k, order in enumerate(t["lab"]):
            tags = list(range(20))
            paired = set()
            cursor = [0] * 20
            for a, b in front._contacts(order):
                v = int(w[k, a, cursor[a]])
                cursor[a] += 1
                cursor[b] += 1
                if v in (22, 58):
                    if {tags[a], tags[b]} & paired:
                        raise ValueError("reused hand")
                    paired.update([tags[a], tags[b]])
                    strict += 1
                if v // 3 % 3 != v // 27:
                    tags[a], tags[b] = tags[b], tags[a]
            if not paired.issubset(tags[a] for a in np.flatnonzero(h[k])):
                raise ValueError("pair survived")
    if strict != i["strict_repairs"]:
        raise ValueError("strict count")
    return strict


def score():
    frozen = A.HERE / "forecast.json"
    predictions = json.loads(frozen.read_bytes())
    anchors = {}
    random = {}
    for arm, probe, r in A.load("fit"):
        ctrl = arm[-1]
        if probe is not None:
            raise ValueError("opening with threshold")
        random.setdefault(ctrl, []).append(r)
        if arm[3] == A.SEED:
            anchors[ctrl] = r
    summaries = {}
    for ctrl, group in random.items():
        totals = natural.summarize([r[:2] for r in group], ctrl == "undepleted")
        totals["strict"] = sum(follow(r) for r in group)
        summaries[law.TAGS[ctrl]] = totals
    rows = {}
    for arm, probe, r in A.load("test"):
        _, i, j, k, ctrl = arm
        info, t, h = r
        origin, u, _ = anchors[ctrl]
        if info != origin:
            raise ValueError("different words")
        F.check(info, t)
        for field in ("lo", "hi", "lab", "close", "rate"):
            np.testing.assert_array_equal(t[field], u[field])
        np.testing.assert_array_equal(np.flatnonzero(h[0]), [0, 3, 4])
        np.testing.assert_array_equal(t["view"][0, 0], u["view"][0, 0])
        np.testing.assert_array_equal(t["view"][0, 3:5], A.banks()[[0, 1], [i, j]])
        rows[arm] = (probe, r)
    results = {
        tag: compare(rows, ctrl, predictions["arms"][tag]["settings"])
        for ctrl, tag in law.TAGS.items()
    }
    disjoint = []
    for key in ("00", "01", "10", "11"):
        for mode in ("plus", "minus"):
            x, y = [
                results[law.TAGS[c]]["settings"][key]["bands"][mode]
                for c in (None, "undepleted")
            ]
            if max(x[0], y[0]) > min(x[1], y[1]):
                disjoint.append([key, mode])
    return dict(
        receipt=packet.digest(A.paths("test")[0]),
        forecast=packet.digest(frozen),
        energy_reader=packet.digest(A.HERE / "../unison_clasp/natural.py"),
        arms=results,
        disjoint=disjoint,
        fresh=fresh(rows),
        ordinary=summaries,
    )


if __name__ == "__main__":
    path = A.HERE / "score.json"
    result = score()
    if path.exists() and json.loads(path.read_text()) != result:
        raise ValueError("changed result")
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
