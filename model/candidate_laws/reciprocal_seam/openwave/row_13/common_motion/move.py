"""Test controlled transport on enrolled contacts, keeping every tagged word."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise, permutations, product
import json
from types import SimpleNamespace
import networkx as nx
import numpy as np
from .floor import HERE, UNIT, up, down, bounds, D, BUDGET
from ...row_04.quantum_flight import launch
from ..coherent_exit import support
from ..contrast_floor.measure import root, spectrum
from ..gradient_release.cycles import BLANK, plan
from ..uniform_release import measure as source
from ....electric import swap_term, CHARGE_THIRDS

# Each triple retains its members. Order is chosen later on the transfer tree.
SITES = {
    "neutral": (
        ((10, 36, 74), (13, 33, 35), (34, 73, 75), 9),
        ((9, 37, 78), (6, 7, 20), (10, 36, 74), 11),
    ),
    "positive": (
        ((6, 9, 11), (20, 78, 79), (10, 36, 39), 37),
        ((37, 39, 78), (6, 7, 20), (8, 10, 11), 9),
    ),
}


def chart(g, mounted):
    f, _ = launch.complete()
    edges = sorted(g.edges)
    assert set(edges) == set(f.edges)
    c = SimpleNamespace(
        C=f.c[[list(f.edges).index(e) for e in edges]].astype(int),
        D=np.zeros((80, 105), int),
        area=np.array([F(round(v * 6), 6) for v in f.area], dtype=object),
    )
    for i, (a, b) in enumerate(edges):
        c.D[a, i], c.D[b, i] = 1, -1
    assert not np.any(c.D @ c.C)
    if mounted:
        prev = source.Calendar(g, support.ARCHIVE)
        for k in ("C", "area", "D"):
            assert np.array_equal(getattr(prev, k), getattr(c, k))
    spectrum(c)
    return c


def place(start, layout, tree):
    a, b, h, probe = layout
    choices = []
    dist = dict(nx.all_pairs_shortest_path_length(tree))
    for groups in permutations((a, b, h)):
        for pp in product(*(permutations(v) for v in groups)):
            end = sum(pp, ()) + (probe,)
            distances = [dist[x][y] for x, y in zip(start, end, strict=True)]
            choices.append((distances.count(0), sum(distances), end))
    return min(choices)[-1]


def transfer(edges, tree, start, end):
    labels = list(range(80))
    net = np.zeros((80, 105), int)
    word = []
    for a, b in zip(start, end, strict=True):
        path = nx.shortest_path(tree, labels.index(a), b)
        moves = list(pairwise(path))
        for u, v in moves + moves[-2::-1]:
            i, j = sorted((u, v))
            k = edges.index((i, j))
            word.append(k)
            net[labels[i], k] -= 1
            net[labels[j], k] += 1
            labels[i], labels[j] = labels[j], labels[i]
    assert [labels[i] for i in end] == list(start)
    return net[list(start)], word


def number(g, sites, events):
    # A repeated loop has identity stock permutation. Test that fact and
    # price a single loop on symbolic inputs before applying its multiplicity.
    assert BLANK not in sites
    edges = sorted(g.edges)
    size, _, _, instructions = plan(g, edges, events, 13, sites)
    digest = sha256()
    for slot, steps in zip(events, instructions, strict=True):
        labels = list(range(80))
        totals = np.zeros((80, len(edges)), dtype=int)
        for face, loop, k in steps:
            for section, times in ((face, 1), (loop, k), (face[::-1], 1)):
                digest.update(
                    bytes([len(section)]) + section + int(times).to_bytes(8, "little")
                )
                before = labels.copy()
                for j in section:
                    a, b = edges[j]
                    totals[labels[a], j] -= times
                    totals[labels[b], j] += times
                    labels[a], labels[b] = labels[b], labels[a]
                if times != 1:
                    assert labels == before
        assert labels == list(range(80))
        target = np.zeros_like(totals)
        target[list(sites)] = slot
        target[BLANK] = -slot.sum(axis=0)
        assert np.array_equal(totals, target)
        digest.update(b"\xff")
    return int(size), digest.hexdigest()


def norm(c, e, b):
    t = sum(e * e) + sum(c.area * b * b) - F(1, 3) * sum((e @ c.C) * b)
    assert t >= 0
    return t


def close(c, initial, post):
    e = initial.astype(object)
    b = np.zeros((len(initial), len(c.area)), dtype=object)
    for i, p in enumerate(post):
        e = e + p
        if i != 10:
            b = b - ((e @ c.C) / c.area) * F(1, 3)
            e = e + (b @ c.C.T) * F(1, 3)
    return e, b


def endpoint(g, c, meter, spec, report, drives, layout, expected):
    edges = sorted(g.edges)
    tree = source.opening_tree(g)
    start = tuple(spec["sites"])
    end = place(start, layout, tree)
    assert all(x != y for x, y in zip(start[:9], end[:9], strict=True))
    assert nx.is_connected(g.subgraph(end[:9])) == expected
    q = np.array([row["q"] for row in spec["rows"]], int)
    assert q.shape == (81, 10)
    incidence = np.eye(80, dtype=int)

    def paths(s):
        return source.columns(g, tree, s)

    def grad(s):
        return meter.exact[list(s)] @ c.D * F(1, meter.den)

    def acts(s):
        return np.stack([drives[j] for j in s], axis=1)

    old, new = grad(start), grad(end)
    changes, swaps = transfer(edges, tree, start, end)
    assert np.array_equal(changes, paths(end) - paths(start))
    assert np.array_equal(
        changes @ c.D.T, incidence[list(end)] - incidence[list(start)]
    )
    events = acts(end) - acts(start)
    count, sha = number(g, end, events)
    motion_field, bm = close(c, changes, events)
    motion = motion_field - new + old
    det, bd = close(c, paths(end), acts(end))
    det = det - new
    det = det - det[0]
    assert not np.any(motion @ c.D.T) and not np.any(det @ c.D.T)
    # The original release radius applies on every sharp word at every age.
    radius = F(spec["residual_radius"])
    residual = []
    removed = []
    first = []
    opening = []
    closing = []
    for i, word in enumerate(q):
        e = word @ new
        assert not np.any(e @ c.C)
        assert np.array_equal(e @ c.D.T, word @ incidence[list(end)])
        w0 = word @ old
        opening.append(sum(w0 * w0) / 18)
        assert opening[-1] == F(spec["rows"][i]["gradient"])
        closing.append(sum(e * e) / 18)
        burst = root(norm(c, word @ motion, word @ bm), True)
        residual.append((radius + burst) ** 2 / 18)
        omitted = w0 + word @ changes - e
        removed.append(max(0, root(sum(omitted * omitted)) - radius) ** 2 / 18)
        kick = omitted + word @ events[0]
        assert not np.any(kick @ c.D.T)
        first.append(max(0, root(sum(kick * kick)) - radius) ** 2 / 18)
    before = F(spec["release"])
    base = sum(closing) / 81
    price = base + sum(residual) / 81
    bare = base + sum(removed) / 81
    shift = [v - w for v, w in zip(closing, opening, strict=True)]
    assert bare > before + BUDGET
    assert (price <= before + BUDGET) == expected
    # Price every detector stroke on the same tagged terminal arms.
    radii = {}
    detector_count = []
    for a, b in combinations(range(9), 2):
        o = ",".join(map(str, sorted((start[a], start[b]), key=source.END.index)))
        old_loss = F(report["comparisons"][o]["unit_squared_norm"])
        extra = norm(c, motion[a] - motion[b], bm[a] - bm[b])
        last = norm(c, det[a] - det[b], bd[a] - bd[b])
        r = root(old_loss, True) + root(extra, True) + root(last, True)
        radii[a, b] = r
        diff = acts(end)[:, a] - acts(end)[:, b]
        size, _ = number(g, (end[a], end[b]), np.stack([diff, -diff], axis=1))
        detector_count.append(
            size + 2 * nx.shortest_path_length(tree, end[a], end[b]) - 1
        )
    scores = []
    for v in q:
        bound = []
        for u in q:
            indices = np.flatnonzero(u != v)
            if len(indices) == 2:
                a, b = map(int, indices)
                assert v[a] == u[b] and v[b] == u[a]
                bound.append((int(v[a] - v[b]) * radii[a, b]) ** 2 / 72)
        assert len(bound) == 8
        scores.append(sum(bound))
    deficit = sum(scores) / 81
    assert deficit < D
    return dict(
        end=end,
        changed_sites=len(set(end[:9]) - set(start[:9])),
        pieces=nx.number_connected_components(g.subgraph(end[:9])),
        bare_swaps=swaps,
        circulation_swaps=count,
        stroke_sha256=sha,
        largest_detector_booking=max(detector_count),
        steady=down(base),
        released_upper=up(price),
        bare_lower=down(bare),
        first_transverse_whole_units=int(sum(first) / 81),
        mean_change_upper=up(price - before),
        maximum_steady_change=up(max(shift)),
        above_allowance=sum(int(t > BUDGET) for t in shift),
        below_zero=sum(int(t < 0) for t in shift),
        exchange_deficit_upper=up(deficit),
    )


def test_inputs():
    for i, j in product(range(7), repeat=2):
        r = swap_term(i, j, 13)
        assert (r.left, r.right, r.flux, r.amplitude) == (
            j,
            i,
            13 + CHARGE_THIRDS[j] - CHARGE_THIRDS[i],
            1,
        )
    return support.kernel()


def compute(mounted=False):
    data, g = support.source(mounted)
    c = chart(g, mounted)
    meter = source.Meter(g)
    drives = json.loads((HERE / "drives.json").read_bytes())
    fields = np.array(drives["post"]) @ c.C.T
    assert fields.shape == (11, len(drives["sites"]), 105) and not np.any(
        fields @ c.D.T
    )
    program = {j: fields[:, k] for k, j in enumerate(drives["sites"])}
    report_path = HERE.parent / "contrast_floor/readings.json"
    report = json.loads(report_path.read_bytes())
    assert report["level1_manifest_sha256"] == support.MANIFEST
    out = dict(
        release=data["release"],
        manifest_sha256=support.MANIFEST,
        archive_sha256=data["sphere_sha256"],
        parent_sha256=support.HASH,
        contrast_sha256=sha256(report_path.read_bytes()).hexdigest(),
        programme_sha256=sha256((HERE / "drives.json").read_bytes()).hexdigest(),
        unit=UNIT,
        budget=str(BUDGET),
        quiet=test_inputs(),
        floor=bounds(g, meter),
    )
    for name, layouts in SITES.items():
        spec = data[name]
        before = F(spec["release"])
        routes = [
            endpoint(g, c, meter, spec, report, program, t, i == 0)
            for i, t in enumerate(layouts)
        ]
        assert out["floor"][name] > up(before + BUDGET)
        out[name] = dict(
            start=spec["sites"],
            release_upper=up(before),
            allowed_upper=up(before + BUDGET),
            together=routes[0],
            apart=routes[1],
        )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = json.dumps(compute(args.archive), indent=2) + "\n"
    path = HERE / "result.json"
    if args.write:
        path.write_text(text)
    assert path.read_text() == text
    print("Verified two controlled moves and two split controls.")
