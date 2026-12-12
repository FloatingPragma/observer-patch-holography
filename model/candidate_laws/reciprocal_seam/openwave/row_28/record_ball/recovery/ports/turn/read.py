"""Binding the two proposed sky maps to booked gateway records."""

import argparse
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from model.executable_model import carrier
from .......coupled.gauge import pointed_chart as pc
from .....normal_transport import stations

from ...screen.ruler import sky
from ..marker import read as marker

HERE = Path(__file__).resolve().parent
SELECT = (1597150791, 1597150843, 1597172108, 1597151106)
RAW = HERE / "bookings.json"
V = sky.V
ORDER = range(3)
PORTS = range(12)
GROUP = pc.proper_actions(carrier)
IDENTITY = tuple(PORTS)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def extract(root, run):
    folder = root / run
    manifest = folder / "manifest.json"
    assert (
        digest(manifest)
        == json.loads(stations.SURVEY.read_bytes())["manifests_sha256"][run]
    )
    info = json.loads(manifest.read_bytes())

    def array(name, dtype, width):
        f = folder / "material" / name
        assert f.stat().st_size == info["files"][run + "/material/" + name]["bytes"]
        return np.memmap(f, dtype, mode="r", shape=(info["owners"], width))

    keys = array("keys.u64", "<u8", 1).ravel()
    neighbours = array("neighbors.u32", "<u4", 3)
    rows = array("rows.u8", "u1", 48)
    labels = array("ports.u8", "u1", 3)
    core = array("core-mask.u8", "u1", 1)

    def station(u):
        i = int(keys.searchsorted(u))
        assert keys[i] == u and core[i, 0] and rows[i, 47]
        return dict(
            owner=u,
            peers=keys[neighbours[i]].tolist(),
            mouths=labels[i].tolist(),
            row=bytes(rows[i]).hex(),
        )

    answer = []
    for u in SELECT:
        a = station(u)
        row = bytes.fromhex(a["row"])
        assert row[22] == 1
        b = station(a["peers"][row[23]])
        answer.append([a, b])
    return answer


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in ORDER)


@cache
def centre(key, geodesic):
    path = sky.screen.track(key)
    if geodesic:
        a, b, c = sky.descend(path, sky.roots(), True)
        return sky.unit(sky.add(sky.add(a, b), c))
    corners = sky.descend(path, [(1, 0, 0), (0, 1, 0), (0, 0, 1)], False)
    bary = tuple(sum(x) / Fraction(3) for x in zip(*corners, strict=True))
    return sky.balanced(bary)


def vertices():
    h = (1 + V.sqrt(5)) / 2
    return [
        sky.unit(v)
        for v in [
            (-1, h, 0),
            (1, h, 0),
            (-1, -h, 0),
            (1, -h, 0),
            (0, -1, h),
            (0, 1, h),
            (0, -1, -h),
            (0, 1, -h),
            (h, 0, -1),
            (h, 0, 1),
            (-h, 0, -1),
            (-h, 0, 1),
        ]
    ]


def score(row, geodesic, yaw=False):
    def direction_of(key):
        u = centre(key, geodesic)
        if not yaw:
            return u
        # Rotate the whole chart about observer 0, then use the same polar rule.
        n0 = centre(sky.screen.isolation.RECEIVER, False)
        w = cross(n0, u)
        c = sky.dot(n0, u)
        return tuple((4 * u[i] + 3 * w[i] + c * n0[i]) / 5 for i in ORDER)

    n = direction_of(row["owner"])
    assert abs(n[2]) < V.mpf(9) / 10
    x = sky.unit(cross((0, 0, 1), n))
    y = cross(n, x)
    frame = vertices()
    fixed, all_lapses, chords = [], [], []
    for owner in row["peers"]:
        delta = sky.add(direction_of(owner), sky.mul(-1, n))
        b = V.sqrt(sky.dot(delta, delta)) / 2
        chords.append(2 * b)
        direction = sky.unit(delta)
        tx, ty = sky.dot(x, direction), sky.dot(y, direction)
        assert sky.dot(n, direction).a <= -b.a and sky.dot(n, direction).b >= -b.b
        fixed.append([sky.dot(p, (tx, ty, -b)) for p in frame])
        z = -V.mpf([0, 1]) * b
        arm = sky.unit((tx, ty, z))
        all_lapses.append([sky.dot(p, arm) for p in frame])

    def total(panel, t):
        return sum(panel[j][t[j]] for j in ORDER)

    scores = {t: total(fixed, t) for t in permutations(PORTS, 3)}
    ranked = sorted(scores, key=lambda t: scores[t].a, reverse=True)
    best = ranked[0]

    def highest(others):
        values = list(others)
        return V.mpf([max(m.a for m in values), max(m.b for m in values)])

    gap = scores[best] - highest(m for t, m in scores.items() if t != best)
    feasible = ranked[: 2 if geodesic or yaw else 1]
    if geodesic or yaw:
        feasible = sorted(feasible)
        best, other = feasible
        (change,) = [k for k in ORDER if best[k] != other[k]]
        assert (best[change], other[change]) in [(8, 9), (10, 11)]
        gap = chords[change] * frame[other[change]][2]
    assert gap > 0
    floor = total(all_lapses, best)
    separation = floor - highest(
        total(all_lapses, t) for t in scores if t not in feasible
    )
    assert separation > 0
    return dict(
        choice=list(best),
        score_gap_scaled=sky.box(gap * 10 ** (62 if geodesic or yaw else 0)),
        at_zero=[list(t) for t in feasible],
        remaining_margin=sky.box(separation),
    )


def chart(a, b, i, j):
    fa = pc.choose_frame(GROUP, a, a[i])
    fb = pc.choose_frame(GROUP, b, b[j])
    return pc.mul(pc.inv(fb), fa)


def compare(a, b):
    i, j = a["peers"].index(b["owner"]), b["peers"].index(a["owner"])
    row = bytes.fromhex(a["row"])
    assert row[22] == 1 and row[23] == i and row[25:27] == row[27:29]
    assert list(row[27:29]) == [a["mouths"][i], b["mouths"][j]]
    result = dict(
        owners=[a["owner"], b["owner"]],
        slots=[i, j],
        pointers=list(row[27:29]),
        signed_chart=row[24],
    )
    for label, geodesic in [("midpoint", True), ("equal", False), ("rotated", False)]:
        left, right = (
            score(a, geodesic, label == "rotated"),
            score(b, geodesic, label == "rotated"),
        )
        x, y = left["choice"], right["choice"]
        t = chart(x, y, i, j)
        oriented = t if a["owner"] < b["owner"] else pc.inv(t)
        index = 2 * GROUP.index(oriented) + int(a["owner"] > b["owner"])
        assert t[x[i]] == y[j]
        result[label] = dict(
            ends=[left, right], pointers=[x[i], y[j]], signed_chart=index
        )
    return result


def rings():
    rows, faces = stations.check()
    loops = []
    for f in faces:
        action = IDENTITY
        turns = []
        for i, u in enumerate(f):
            a, b = rows[u], rows[f[(i + 1) % len(f)]]
            h, j = a["neighbors"].index(b["owner"]), b["neighbors"].index(u)
            t = chart(a["ports"], b["ports"], h, j)
            turns.append(GROUP.index(t))
            action = pc.mul(t, action)
        loops.append(dict(owners=f, turns=turns, return_map=list(action)))
    return loops


def pulse():
    """Predict the seven test bins from signed link inputs, before decoding a pair."""
    cat = json.loads(marker.CAT.read_bytes())
    rows = json.loads(marker.SOURCE.read_bytes())["rows"]
    receipt = marker.HERE / "record.json"
    measured = json.loads(receipt.read_bytes())
    assert measured["stations_sha256"] == digest(marker.SOURCE)
    book = marker.ports.HERE / "record.json"
    assert measured["parent_sha256"] == digest(book)
    theory = marker.forecast(marker.angular(json.loads(book.read_bytes())))
    manifest = marker.FIELD / "manifest.json"
    assert measured["chart_sha256"] == digest(manifest)
    assert measured["catalogue_sha256"] == digest(marker.CAT)
    edges, shots = marker.history(
        json.loads(manifest.read_bytes()), cat["source"], False
    )
    result = {}
    test = marker.CHECK
    for row, item in zip(rows, cat["listeners"], strict=True):
        a = row["receiver"]
        n = item["first_sample"]
        peers = [link["peer"] for link in row["links"]]
        values = [
            Fraction(
                int(shots[n][edges.index(tuple(sorted((a, b))))])
                * (1 if a < b else -1),
                9**n,
            )
            for b in peers
        ]
        f = abs(Fraction(item["increment"]))
        assert sorted(values) == [-f, 0, f]
        panel = dict(owner=a, peers=peers, changes=list(map(str, values)))
        for key, mid in (("midpoint", True), ("equal", False), ("rotated", False)):
            labels = score(panel, mid, key == "rotated")["choice"]
            pos, neg = labels[values.index(f)], labels[values.index(-f)]
            pred = np.sin(float(f) / 54) * (theory[test, pos] - theory[test, neg]) / 3
            observed = np.array(measured["stations"][item["label"]]["signed"])[test]
            diff = abs(observed - pred)
            panel[key] = dict(
                pair=[pos, neg],
                prediction=marker.numbers(pred),
                max_error=round(float(max(diff)), 14),
                worst_bin=test[int(diff.argmax())] if max(diff) > 1e-13 else None,
            )
        result[item["label"]] = panel
    return dict(marker_sha256=digest(receipt), bins=test, stations=result)


def record(root=None):
    raw = json.loads(RAW.read_bytes())
    source = json.loads(stations.SURVEY.read_bytes())
    if root:
        for name in source["manifests_sha256"]:
            assert raw == extract(root, name)
    return dict(
        release=source["release"],
        manifests=source["manifests_sha256"],
        bookings_sha256=digest(RAW),
        stations_sha256=digest(stations.HERE / "stations.json"),
        comparisons=[compare(*pair) for pair in raw],
        loops=rings(),
        pulse=pulse(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2))
