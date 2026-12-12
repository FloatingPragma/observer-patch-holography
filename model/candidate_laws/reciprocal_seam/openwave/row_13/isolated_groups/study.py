"""Can a group leave after two ordinary openings without exchanging work?"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import subprocess

import networkx as nx
import numpy as np

from ..field_tags import study as prior
from ..free_threshold import search
from ..colour_selection import study as colours
from ...row_14.ordinary_mass import study as clock

HERE = Path(__file__).resolve().parent
MAIN = (50, 56, 53, 40), ((49, 51), (48, 52), (54, 55))
REVERSE = (72, 50, 54, 51), ((74, 75), (53, 73), (52, 55))
SPLIT = (22, 56, 61, 52), ((76, 79), (40, 43), (41, 58))
KEYS = ("LL", "LU", "UL", "UU")


def charges(layout):
    (a, b, x, y), pairs = layout
    six = tuple(sorted(sum(pairs, ())))
    return [(six, tuple(sorted(k))) for k in product((a, x), (b, y))]


def near(g, m):
    triples = sorted(
        {tuple(sorted((i, a, b))) for i in g for a, b in combinations(g[i], 2)}
    )
    assert len(triples) == 183
    den = 18 * m.den
    aims = [m.work(cfg) * den for cfg in charges(MAIN)]
    assert max(map(abs, m.exact.ravel())) < 10**24
    assert all(x.denominator == 1 and 0 < x < 10**25 for x in aims)
    adj = nx.to_numpy_array(g, nodelist=range(80), dtype=int)
    raw = [
        *m.exact.flat,
        *adj.flat,
        *sum(triples, ()),
        *(int(aims[j]) for j in [0, 2, 1, 3]),
    ]
    with TemporaryDirectory() as folder:
        binary = Path(folder) / "gaps"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", str(HERE / "gaps.cpp"), "-o", str(binary)],
            check=True,
        )
        out = subprocess.check_output(
            [binary], input=" ".join(map(str, raw)), text=True
        )
    count, *lines = out.splitlines()
    rows = []
    for j, line in zip([0, 0, 2, 2, 1, 1, 3, 3], lines, strict=True):
        gap, a, b, c, p = map(int, line.split())
        groups = [[triples[i // 3][(i + k) % 3] for k in range(3)] for i in (a, b, c)]
        sites = sum(groups, [])
        assert len(set(sites + [p])) == 10 and not nx.is_connected(g.subgraph(sites))
        cfg = (
            tuple(sites[1::3] + sites[2::3]),
            (sites[6], p) if j % 2 else (sites[0], sites[3]),
        )
        assert m.work(cfg) * den == aims[j] + gap
        assert gap > 0 if len(rows) % 2 else gap < 0
        rows.append(
            dict(
                key=KEYS[j],
                groups=groups,
                probe=p,
                delta=str(F(gap, den)),
                change=float(F(gap, den)),
            )
        )
    return dict(per_sign=int(count), records=rows)


def small_charges(m, cfgs):
    """One negative site, three positive. Use the same necessary residue test."""
    p = search.PRIME
    f = [int(r % p) for r in m.exact[:, 1]]
    target = set()
    prices = {m.work(q) for q in cfgs}
    assert 0 not in prices
    for c, w in cfgs:
        v = sum(f[i] for i in c) - 3 * sum(f[i] for i in w)
        target.update([v % p, -v % p])
    look = {}
    for i, y in enumerate(f):
        for t in target:
            look.setdefault((t + 3 * y) % p, []).append(i)
    n = 0
    for c in combinations(range(80), 3):
        for i in look.get(sum(f[x] for x in c) % p, ()):
            if i not in c:
                n += 1
                assert m.work((c, (i,))) not in prices
    return n


def separated(g, q, positive):
    """Enumerate all groupings, with any location for every neutral weak."""
    tips, lows = q
    for ids in colours.matchings(range(6)):
        pairs = [(tips[i], tips[j]) for i, j in ids]
        choices = []
        for i, j in pairs:
            left, right = set(g[i]), set(g[j])
            places = left | right if g.has_edge(i, j) else left & right
            choices.append(sorted(places - set(tips)))
        for loc in product(*choices):
            if len(set(loc)) < 3 or len(set(loc) & set(lows)) != 2 - positive:
                continue
            groups = [[w, u, v] for w, (u, v) in zip(loc, pairs, strict=True)]
            free = set(lows) - set(loc)
            assert len(free) == positive
            # One uncharged companion of a neutral group can occupy any non-core site.
            parts = nx.number_connected_components(g.subgraph(tips + loc))
            yield (
                parts,
                groups,
                next(iter(free)) if free else min(set(g) - set(tips + loc)),
            )


def open_source(t, d, m, layout):
    """Replay both orders, all signed colour terms and all 16 fine outcomes."""
    (a, b, x, y), pairs = layout
    six = sum(pairs, ())
    elected, positions = colours.layout(t, six)
    assert positions == ((0, 1), (2, 3), (4, 5))
    g = m.graph
    valid = []
    for marks in permutations([a, b, x, y], 3):
        if all(
            nx.is_connected(g.subgraph([w, *pair]))
            for w, pair in zip(marks, pairs, strict=True)
        ):
            valid.append(marks)
    assert valid == [(a, b, x)]
    q0 = np.zeros(80, object)
    q0[list(six)] = 1
    q0[[a, b]] = -3
    E = d.T @ m.exact @ q0
    keys = Counter()
    reports = {}
    for order in permutations([(a, x), (b, y)]):
        for word, sign in colours.DET.items():
            vals = [0] * 80
            for h, k in zip(six, word, strict=True):
                vals[h] = k
            vals[a] = vals[b] = 6
            for gates in product(prior.repair_terms(6, 0), repeat=2):
                stocks = vals.copy()
                path = np.zeros(len(t.seams), int)
                phase = sign
                for j, ((u, v), gate) in enumerate(zip(order, gates, strict=True)):
                    assert {
                        (i, r)
                        for i in (a, b)
                        for r in g[i]
                        if stocks[i] == 6 and not stocks[r]
                    } == set(order[j:])
                    stocks[u], stocks[v] = gate.left, gate.right
                    path[t.seams.index(tuple(sorted((u, v))))] = gate.flux * (
                        1 if u < v else -1
                    )
                    phase *= int(2 * gate.amplitude)
                key = "".join("L" if stocks[k] == 5 else "U" for k in (a, b))
                assert tuple(stocks[h] for h in six) == word
                assert phase == sign * (-1) ** key.count("L")
                keys[key] += 1
                q = np.array([prior.Q[z] for z in stocks], object)
                assert np.array_equal(d @ (E + m.den * path.astype(object)), m.den * q)
                if key in reports:
                    assert np.array_equal(reports[key][0], q) and np.array_equal(
                        reports[key][1], path
                    )
                reports[key] = (q, path)
    assert keys == dict.fromkeys(KEYS, 384)
    return elected, reports, E


def exercise(t, d, m, field, layout, matches):
    (a, b, x, y), pairs = layout
    elected, reports, e = open_source(t, d, m, layout)
    g = m.graph
    steady = {}
    rows = {}
    core = set(sum(pairs, ())) | {a, b, x}
    for i, (key, cfg, options) in enumerate(
        zip(KEYS, charges(layout), matches, strict=True)
    ):
        q, v = reports[key]
        assert set(cfg[0]) == set(np.flatnonzero(q == 1)) and set(cfg[1]) == set(
            np.flatnonzero(q == -3)
        )
        W = steady[key] = m.work(cfg)
        total = e + m.den * v.astype(object)
        work = F(int(total @ total), 18 * m.den**2)
        assert work >= W
        cuts = [int(q[h] + 2) for h in (a, b, x)]
        assert sum(cuts) == -q[y]
        comp = Counter()
        example = None
        for candidate in options:
            for parts, groups, probe in separated(g, candidate, i % 2):
                comp[parts] += 1
                if (
                    parts > 1
                    and all(g.has_edge(u, v) for _, u, v in groups)
                    and example is None
                ):
                    example = {"groups": groups, "probe": probe}
        if layout != SPLIT:
            assert options == [cfg] and nx.is_connected(g.subgraph(cfg[0]))
            assert comp == {1: 3 if i % 2 == 0 else 6}
        dist = nx.single_source_shortest_path_length(g, pairs[1][1])
        shell = [
            int(sum(q[h] for h in core if dist[h] == r))
            for r in range(max(dist[h] for h in core) + 1)
        ]
        rows[key] = {
            "price": str(W),
            "stationary": float(W),
            "total": float(work),
            "cuts": cuts,
            "shells": shell,
            "equal_patterns": len(options),
            "groupings": [comp[k] for k in (1, 2, 3)],
            "split": example,
        }
    echo = clock.readout(field, reports, steady)
    return {
        "weak": [a, b, x, y],
        "pairs": elected["selected"],
        "branches": rows,
        "echo": echo,
        "neutral_excess": [float(steady[j + "L"] - steady[j + "U"]) for j in "LU"],
    }


def run(mounted=False, full=False):
    t, c, a, div, _, sha = prior.loc.src.chart(1, mounted)
    m = prior.Meter(nx.Graph(t.seams))
    field = prior.loc.Field(c.toarray(), a, t.seams, 1)
    layouts = [MAIN, REVERSE, SPLIT]
    cfgs = sum([charges(w) for w in layouts], [])
    n, h, hits = search.compare(m, cfgs)
    smaller = small_charges(m, cfgs)
    records = [
        exercise(t, div.toarray().astype(int), m, field, w, hits[4 * i : 4 * i + 4])
        for i, w in enumerate(layouts)
    ]
    assert all(v > 0 for v in records[0]["neutral_excess"])
    assert all(v < 0 for v in records[1]["neutral_excess"])
    assert records[2]["branches"]["LL"]["split"]
    gaps = (
        near(m.graph, m)
        if full
        else json.loads((HERE / "result.json").read_bytes())["gaps"]
    )
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": prior.loc.src.PINS[0],
        "archive_sha256": sha,
        "residues": n,
        "candidates": h,
        "small_candidates": smaller,
        "charts": records,
        "gaps": gaps,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--mounted", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    text = json.dumps(run(args.mounted, args.full), indent=2, ensure_ascii=False) + "\n"
    receipt = HERE / "result.json"
    if args.write:
        assert args.full
        receipt.write_text(text)
    assert receipt.read_text() == text
    print("Three preparations, twelve outcomes and the nearest split prices agree.")
