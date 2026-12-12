"""Electric returns and an independent energy comparison on four groups."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json

import sympy as sp

from ..operational_endpoint import read as pulse


def homes(c):
    inc = {i: set() for i in sorted(c.owners)}
    for j, col in enumerate(c.curl):
        for edge in col:
            for i in c.seams[edge]:
                inc[i].add(j)
    return {
        i: sorted(indices, key=lambda j: (c.areas[j], j)) for i, indices in inc.items()
    }


def collision(c, inc):
    """Match disjoint triples with equal weights and all nine launch readings."""
    fronts = {}
    for i, indices in inc.items():
        if len(indices) != 3:
            continue
        gram = tuple(
            tuple(
                sum(v * c.curl[k].get(edge, 0) for edge, v in c.curl[j].items())
                for k in indices
            )
            for j in indices
        )
        fronts[i] = (tuple(c.areas[j] for j in indices), gram)

    def second(i):
        return tuple(
            pulse.readbacks(c.curl, c.areas, {j: 1}, [j], 1)[1][0] for j in inc[i]
        )

    candidates = [
        (i, j)
        for i, j in combinations(fronts, 2)
        if fronts[i] == fronts[j] and set(inc[i]).isdisjoint(inc[j])
    ]
    readings = {
        i: second(i) for i in sorted(set(x for pair in candidates for x in pair))
    }
    different = [(i, j) for i, j in candidates if readings[i] != readings[j]]
    i, j = next(
        (i, j)
        for i, j in different
        if all(a != b for a, b in zip(readings[i], readings[j], strict=True))
    )
    weights, gram = fronts[i]
    return dict(
        matched=len(candidates),
        unequal=len(different),
        owners=[i, j],
        faces=[inc[i], inc[j]],
        weights=list(map(str, weights)),
        first=gram,
        second=[list(map(str, readings[k])) for k in (i, j)],
    )


def recover(h):
    """Infer all four weights, without a census, from inverse electric responses."""
    off = [h[i, j] for i, j in combinations(range(3), 2)]
    assert h == h.T and off[0] == off[1] == off[2] > 0
    areas = [Q(1 / (h[i, i] - off[0])) for i in range(3)]
    assert min(areas) > 0
    return areas + [Q(1 / off[0])]


def electric(c, indices):
    p = pulse.polynomial(c.curl, c.areas, len(c.seams))
    out = sp.zeros(3)
    trials = []
    for i, j in enumerate(indices):
        bank = pulse.readbacks(c.curl, c.areas, {j: 1}, indices, 2 * (len(p) - 1))
        for k, seq in enumerate(zip(*bank, strict=True)):
            # P annihilates each launch by the self check. Symmetry then gives
            # the same recurrence on every cross reading.
            if k == i:
                out[k, i] = pulse.check(seq, p)
            else:
                m = pulse.moments(seq[: len(p) - 1])
                out[k, i] = -sum(a * b for a, b in zip(p[1:], m, strict=True)) / (
                    9 * p[0]
                )
        trials.append(
            dict(
                face=j,
                readings=len(bank),
                first_two=[[str(x) for x in row] for row in bank[:2]],
                sha256=sha256(
                    json.dumps([[str(x) for x in row] for row in bank]).encode()
                ).hexdigest(),
            )
        )
    assert out == out.T and out.det() > 0
    return out, trials


def magnetic(c, indices, totals, extra):
    """Separate zero-electric preparation. Read signs of all first seam differences."""
    others = sorted(set(range(len(c.curl))) - set(indices))
    field = [-sum(totals) / sum(c.areas[k] for k in others)] * len(c.curl)
    for j, t in zip(indices, totals, strict=True):
        field[j] = t / c.areas[j]
    for k, val in zip(others[:2], (extra, -extra), strict=True):
        field[k] += val / c.areas[k]
    assert sum(v * a for v, a in zip(field, c.areas, strict=True)) == 0
    # E=0 initially. One registered step gives 3 E' = C B.
    seams = [Q(0)] * len(c.seams)
    for col, val in zip(c.curl, field, strict=True):
        for k, sign in col.items():
            seams[k] += val * sign / 3
    recovered = from_seams(c, seams)
    assert recovered == field
    cost = sum(a * v * v for a, v in zip(c.areas, recovered, strict=True)) / 2
    return dict(
        excess_pair=str(extra),
        energy=str(cost),
        seam_hash=sha256(str(list(map(str, seams))).encode()).hexdigest(),
    )


def from_seams(c, seams):
    """Recover all differences on a spanning tree and centre using zero total flux."""
    edges = [[] for _ in c.curl]
    for sides, value in zip(c.sides, seams, strict=True):
        if len(sides) != 2:
            continue
        (i, sign), (j, other) = sides
        assert sign == -other
        edges[i].append((j, -3 * value * sign))
        edges[j].append((i, 3 * value * sign))
    delta = {0: Q(0)}
    todo = [0]
    while todo:
        i = todo.pop()
        for j, value in edges[i]:
            if j in delta:
                assert delta[i] + value == delta[j]
            else:
                delta[j] = delta[i] + value
                todo.append(j)
    shift = sum(a * delta[i] for i, a in enumerate(c.areas)) / sum(c.areas)
    return [delta[i] - shift for i in range(len(c.areas))]


def show(m):
    return [list(map(str, row)) for row in m.tolist()]


def measure():
    manifest = pulse.RUNS / "manifest.json"
    assert sha256(manifest.read_bytes()).hexdigest() == pulse.MANIFEST
    run = json.loads(manifest.read_bytes())["runs"][1]
    digest = sha256((pulse.RUNS / run["archive"]).read_bytes()).hexdigest()
    assert digest == run["archive_sha256"] and run["level"] == 2
    g, r, e = pulse.charts.archive(2)
    c = pulse.charts.sphere_chart("observer 0", "registered", g, r, e)
    inc = homes(c)
    front = inc[0]
    assert len(front) == 3
    response, bank = electric(c, front)
    h = response.inv()
    groups = recover(h)
    assert groups[:-1] == [c.areas[j] for j in front] and sum(groups) == sum(c.areas)
    q = sp.Matrix(groups[:-1])
    assert response == sp.diag(*q) - q * q.T / sum(groups)
    totals = list(map(Q, [1, -2, 3]))
    u = sp.Matrix(totals)
    predicted = Q((u.T * h * u)[0]) / 2
    tests = [magnetic(c, front, totals, extra) for extra in [Q(0), Q(1)]]
    assert Q(tests[0]["energy"]) == predicted < Q(tests[1]["energy"])
    s = sum(groups[:-1])
    radial = Q((q.T * h * q)[0]) / s**2
    assert radial == 1 / s + 1 / groups[-1]
    # Compare the magnetic cost immediately after launch with the group minimum.
    g0, g1 = (sp.Matrix([row["first_two"][k] for row in bank]) for k in (0, 1))
    excess = 9 * (g0 - g1) - g0 * h * g0
    minors = [excess[:k, :k].det() for k in range(1, 4)]
    assert excess == excess.T and min(minors) > 0
    local = Counter()
    for i, faces in inc.items():
        links = [k for k, pair in enumerate(c.seams) if i in pair]
        local[
            sp.Matrix(
                len(links), len(faces), lambda a, b: c.curl[faces[b]].get(links[a], 0)
            ).rank()
        ] += 1
    return dict(
        release=json.loads(manifest.read_bytes())["release"],
        manifest=pulse.MANIFEST,
        archive=digest,
        owners=len(inc),
        rim_ranks=dict(sorted(Counter(map(len, inc.values())).items())),
        home_seam_ranks=dict(sorted(local.items())),
        excess_minors=list(map(str, minors)),
        launches=bank,
        response=show(response),
        inverse=show(h),
        inferred=list(map(str, groups)),
        total=str(sum(groups)),
        radial=str(radial),
        flux=list(map(str, totals)),
        minimum=str(predicted),
        checks=tests,
        control=collision(c, inc),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(json.dumps(measure(), indent=2))
