"""Can electric turns be three independent motions of the same surveyed surface?"""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import lcm
from pathlib import Path
from unittest.mock import patch
import json

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area import read as r

HERE = Path(__file__).resolve().parent
PORT_HASH = "1ddfe8875f8069353e1547eb1da8a8ef9d63aaa5b2a26794e523c6ee23a14c12"
CORE = (0, 1, 2)
RIMS = (0, 1, 3, 5, 6, 9)


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return (b * f - c * e, c * d - a * f, a * e - b * d)


def det(a, b, c):
    return sum(x * y for x, y in zip(a, cross(b, c), strict=True))


def margin(a, b, c):
    """Lower bound on entrywise distance to rank loss by the adjugate."""
    adj = list(zip(cross(b, c), cross(c, a), cross(a, b), strict=True))
    value = det(a, b, c)
    if not value:
        return Q(0)
    return Q(abs(value), 3 * max(sum(map(abs, col)) for col in adj))


def geometry(mounted=None):
    receipt = json.loads((r.HERE / "record.json").read_bytes())
    raw = r.PORTS.read_bytes()
    assert sha256(raw).hexdigest() == receipt["ports_sha256"] == PORT_HASH
    assert receipt["manifests_sha256"] == r.survey.PRIOR["manifests_sha256"]
    packed = json.loads(raw)
    rows = dict(packed)
    with patch.object(r.survey, "DEPTH", r.DEPTH):
        if mounted:
            for run in receipt["manifests_sha256"]:
                assert r.survey.acquire(mounted / run) == packed
        c, n, depth = r.survey.chart(rows.__getitem__)
    assert r.DEPTH == 12 and len(c) == 1059
    src = [i for i, col in enumerate(c) if any(r.survey.START in e for e in col)]
    assert src == [1, 2, 5] and max(depth[i] for i in src) == 1
    sides = defaultdict(list)
    owners = defaultdict(dict)
    for j, col in enumerate(c):
        for edge in col:
            sides[edge].append(j)
        for u, k in r.corners(rows, col):
            assert k not in owners[u]
            owners[u][k] = j
    tris = {
        u: tuple(tri[k] for k in range(3))
        for u, tri in owners.items()
        if len(set(tri.values())) == 3
    }
    pairs = []
    for u, v in sorted(sides):
        if not (u in tris and v in tris):
            continue
        a, b = tris[u], tris[v]
        common = set(a) & set(b)
        if len(common) != 2:
            continue
        j, k = sorted(common)
        assert (a.index(j) - a.index(k)) % 3 != (b.index(j) - b.index(k)) % 3
        if max(depth[i] for i in a + b) <= 2:
            pairs.append((u, v))
    gram = []
    for col in c:
        row = defaultdict(int)
        for e, val in col.items():
            for i in sides[e]:
                row[i] += val * c[i][e]
        gram.append(dict(row))
    return receipt, c, n, depth, src, tris, pairs, gram


def traces(gram, counts, launches):
    scale = lcm(*(3 * n for n in counts))
    d = [2 * scale // (3 * n) for n in counts]
    old = y = [[row.get(a, 0) for a in launches] for row in gram]
    for t in range(24):
        yield t, scale**t, y
        nxt = [
            [
                (2 * y[i][a] - old[i][a]) * scale
                - sum(d[j] * v * y[j][a] for j, v in row.items())
                for a in range(3)
            ]
            for i, row in enumerate(gram)
        ]
        old = [[v * scale for v in row] for row in y]
        y = nxt


def front(y, first):
    """Choose three independent rows from first responses only."""
    ids = []
    for i in sorted(first, key=lambda j: (-sum(map(abs, y[j])), j)):
        if not ids or (len(ids) == 1 and any(cross(y[i], y[ids[0]]))):
            ids.append(i)
        elif len(ids) == 2 and det(y[ids[0]], y[ids[1]], y[i]):
            ids.append(i)
            break
    assert len(ids) == 3
    return ids


def wedges(prev, y, nxt):
    rows = []
    amp = Q(0)
    for i in CORE:
        s = [a + b for a, b in zip(prev[i], nxt[i], strict=True)]
        rows.append(cross(y[i], s))
        amp = max(amp, 2 * sum(map(abs, y[i])) + sum(map(abs, s)))
    safe = margin(*rows)
    assert safe > 0
    for power in range(1, 15):
        eps = Q(1, 10**power)
        if eps * (amp + 4 * eps) < safe:
            break
    else:
        raise ArithmeticError("No error certificate")
    return dict(determinant=str(det(*rows)), epsilon=str(eps))


def record(mounted=None):
    src, _, n, depth, launches, tris, pairs, g = geometry(mounted)
    readings = []
    entered = set()
    starts = []
    folding = []
    cover = []
    for t, scale, y in traces(g, n, launches):
        valid = {i for i in range(len(n)) if depth[i] + t <= 23}
        new = [i for i in valid - entered if any(y[i])]
        if t <= 11:
            ids = front(y, new)
            starts.append(
                dict(
                    t=t,
                    first=len(new),
                    indices=ids,
                    rows=[[str(Q(v, scale)) for v in y[i]] for i in ids],
                )
            )
        entered.update(new)
        panel = {i: tuple(Q(v, scale) for v in y[i]) for i in valid if i in CORE + RIMS}
        readings.append(panel)
        if t > 22:
            continue
        choices = set()
        certified = []
        for u, v in pairs:
            a, b = tris[u], tris[v]
            sites = frozenset(a + b)
            if not sites <= valid:
                continue
            x, z = [y[j] for j in a], [y[j] for j in b]
            if det(*x) * det(*z) >= 0:
                continue
            choices.add(sites)
            if sites <= set(RIMS):
                delta = min(margin(*x), margin(*z)) / scale
                certified.append((delta, u, v))
        cover.append(choices)
        delta, u, v = max(certified)
        assert delta > Q(1, 1000)
        folding.append(
            dict(
                t=t,
                owners=[u, v],
                triangles=[tris[u], tris[v]],
                safe_millionths=int(delta * 10**6),
            )
        )
    # Can any five receivers exhibit opposite determinants at every delay?
    sets = {frozenset()}
    for choices in sorted(cover, key=len):
        sets = {s | w for s in sets for w in choices if len(s | w) <= 5}
    assert not sets
    tests = [
        wedges(readings[max(t - 1, 0)], readings[t], readings[t + 1]) for t in range(22)
    ]
    (p,) = [s for s in src["panels"] if s["face"] == 2]
    assert [str(row[2][1]) for row in readings] == p["electric"]
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports_sha256=PORT_HASH,
        launches=launches,
        receiver_rims=RIMS,
        adjacent_pairs=len(pairs),
        first_responses=starts,
        signs=folding,
        wedges=tests,
        sums=[
            {str(i): list(map(str, row[i])) for i in sorted(row)} for row in readings
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--mounted", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    path = HERE / "record.json"
    text = json.dumps(record(args.mounted), indent=2) + "\n"
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text() == text
