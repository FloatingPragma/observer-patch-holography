"""Upper loss and intact controls, including the correlations of named holders."""

from itertools import permutations, product
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
import json
import sys

import networkx as nx
from math import cos, sin, pi

from ..isolated_groups import study as src
from ..colour_selection.collisions import study as col

HERE = Path(__file__).resolve().parent
LAYOUTS = dict(A=src.MAIN, B=src.REVERSE, C=src.SPLIT)
# Sites for first L and first U, respectively. Cross for the loss comparator.
TARGETS = {"A": [(57, 69)] * 2, "B": [(48, 36), (34, 33)], "C": [(59, 77)] * 2}


def statuses(g, pairs, weak, low, positive):
    """Require all possible pairings on rejection, the actual signs on success."""
    tips = sum(pairs, ())
    assigned = [
        list(r)
        for r in permutations(sorted(weak), 3)
        if all(
            nx.is_connected(g.subgraph((z, *p))) for z, p in zip(r, pairs, strict=True)
        )
    ]
    over = [
        n
        for n, groups, _ in src.separated(g, (tips, tuple(low)), positive)
        if all(r[0] in weak for r in groups)
    ]
    return assigned, over


def upper_moves(g, tips, low, old, new):
    # Endpoint exchange on the actual upper and vacancy. If they
    # touch, it is a single physical booking. Else treat it as a supplied gate.
    assert not (old | new) & (set(tips) | set(low)) and len(old) == len(new) == 2
    delta = sorted(old - new)
    dst = sorted(new - old)
    stocks = {i: (4 if i in old else 0) for i in g}
    stocks.update(dict.fromkeys(tips, 1))
    stocks.update(dict.fromkeys(low, 5))
    for u, v in zip(delta, dst, strict=True):
        t = src.prior.swap_term(stocks[u], stocks[v])
        assert (t.left, t.right, t.flux, t.amplitude) == (0, 4, 0, 1)
        stocks[u], stocks[v] = t.left, t.right
    assert {i for i in g if stocks[i] == 4} == new
    assert all(
        src.prior.repair_terms(stocks[i], stocks[j])[0].amplitude == 1
        for i, j in g.edges
    )


def contacts(g, tips, U):
    return sum(len(set(g[i]) & set(tips)) for i in U)


def pair(g, layout, name, j):
    (a, b, x, y), pairs = layout
    tips = sum(pairs, ())
    v = TARGETS[name][j]
    rows = []
    for t in range(2):
        low = {(a, x)[t], (b, y)[j]}
        old = {a, b, x, y} - low
        if name == "B":
            rest = 49 if not j else (x, b)[t]
        else:
            rest = (y, b)[j]
        endpoint = []
        for k in range(2):
            U = {rest, v[t ^ k]}
            upper_moves(g, tips, low, old, U)
            valid, all_groups = statuses(g, pairs, U | low, low, j)
            assert len(valid) == len(all_groups) == 1 - k
            if not k:
                assert (set(valid[0]) & low) == ({(a, x)[t]} if j else low)
                assert all_groups == [1]
            assert contacts(g, tips, U) == contacts(g, tips, old) == 1 + j
            endpoint.append({z: 4 if z in U else 5 if z in low else 0 for z in g})
        rows.append((low, rest, endpoint))
    # The first opening only changes the off-destination labels below.
    support = sorted(
        z for z in g if z not in v and rows[0][2][0][z] != rows[1][2][0][z]
    )
    shortest, i, h = min(
        (nx.shortest_path_length(g, i, h), i, h) for i in support for h in v
    )
    assert shortest == 3
    for t, k in product(range(2), repeat=2):
        q = rows[t][2][k]
        assert (q[i] == rows[0][2][0][i]) == (t == 0)
        assert (q[h] == 4) == (h == v[t ^ k])
    # A joint read on the shortest route decodes the crossing bit.
    read = [[rows[t][2][0][i], v[t]] for t in range(2)]
    return dict(
        layout=name,
        charge=3 * j,
        destinations=list(v),
        other_upper=[r[1] for r in rows],
        changed=support,
        comparison=nx.shortest_path(g, i, h),
        intact_rule=read,
    )


def expose(g, layout):
    (a, b, x, y), pairs = layout
    tips = sum(pairs, ())
    loc = set((a, b, x, y))
    (hole,) = set(g[x]) - set(tips) - loc
    assert not set(g[hole]).intersection(tips)
    result = []
    for u, v in product((a, x), (b, y)):
        low = {u, v}
        upper = loc - low
        final = upper.copy()
        if x in upper:
            final.remove(x)
            final.add(hole)
        upper_moves(g, tips, low, upper, final)
        valid, any_tag = statuses(g, pairs, final | low, low, int(v == y))
        assert len(valid) == len(any_tag) == int(u == x)
        change = contacts(g, tips, final) - contacts(g, tips, upper)
        assert change == -int(u == a)
        result.append(change)
    return dict(edge=[x, hole], contact_changes=result)


def clock():
    # Relative phases of an upper-vacancy comparison. The actual contact
    # changes J by -1 on both affected branches. Read both signed means.
    rows = []
    for delta in (0, 1 / 18, 12 * pi):
        values = []
        for n in (1, 108):
            phase = -n * delta / 6
            values.append([round(cos(phase), 12), round(sin(phase), 12)])
        rows.append(values)
    assert rows[0] == rows[2] and rows[1][1][1] < -0.84
    return dict(waits=[1, 108], fixed=rows[0], injected=rows[1], alias=rows[2])


def run(mounted=False):
    t, _, _, _, _, sha = src.prior.loc.src.chart(1, mounted)
    g = nx.Graph(t.seams)
    m = src.prior.Meter(g)
    file = src.HERE / "result.json"
    prior = json.loads(file.read_bytes())
    assert (
        sha == prior["archive_sha256"]
        and prior["manifest_sha256"] == src.prior.loc.src.PINS[0]
    )
    checks = []
    for name, record in zip(LAYOUTS, prior["charts"], strict=True):
        layout = LAYOUTS[name]
        assert (
            tuple(record["weak"]) == layout[0]
            and tuple(map(tuple, record["pairs"])) == layout[1]
        )
        (a, b, x, y), pairs = layout
        for key, q in zip(src.KEYS, src.charges(layout), strict=True):
            assert m.work(q) == F(record["branches"][key]["price"])
        weights = Counter()
        for left, right in product(src.prior.repair_terms(6, 0), repeat=2):
            key = "".join("L" if term.left == 5 else "U" for term in [left, right])
            weights[key] += F(int(4 * left.amplitude * right.amplitude) ** 2, 16)
        assert set(weights.values()) == {F(1, 4)} and len(weights) == 4
        checks.extend(pair(g, layout, name, i) for i in range(2))
    # C LL positive control: detached but all three internally identified.
    row = prior["charts"][2]["branches"]["LL"]
    split = row["split"]
    tips = tuple(z for group in split["groups"] for z in group[1:])
    low = (56, 22)
    upper = (40, split["probe"])
    assert m.work((tips, low)) == F(row["price"])
    assert contacts(g, tips, upper) == 1 and not nx.is_connected(
        g.subgraph(tips + low + (40,))
    )
    assert all(nx.is_connected(g.subgraph(q)) for q in split["groups"])
    assert statuses(
        g, tuple(tuple(z[1:]) for z in split["groups"]), set(upper + low), set(low), 0
    ) == ([[40, 56, 22]], [2])
    # In the cyclic odd basis, the determinant only occupies permutations,
    # so its conversion from sorted pair signs changes a common sign.
    v = col.ref.target()
    scores = [int(v @ o[:, :, 0] @ v) for o in col.operators()]
    assert scores == [0] * 4
    pilot = v.copy()
    pilot[:9] *= -1
    bad = [str(F(int(pilot @ o[:, :, 0] @ pilot), 18)) for o in col.operators()]
    assert bad == ["0", "8/9", "8/9", "8/9"]
    return dict(
        release=prior["release"],
        manifest_sha256=prior["manifest_sha256"],
        archive_sha256=sha,
        prior_sha256=src.prior.loc.src.digest(file),
        odd_collisions=scores,
        damaged=bad,
        branches=list(src.KEYS),
        conditional_loss="1/2",
        clock=clock(),
        per_attempt="1/135",
        immediate={n: expose(g, plan) for n, plan in LAYOUTS.items()},
        matched=checks,
        split=split,
        local_distance=0,
        joint_distance=1,
    )


if __name__ == "__main__":
    result = run("--mounted" in sys.argv)
    file = HERE / "result.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(file.read_bytes())
    print("Checked twelve matched pairs, three one-contact escapes and C split.")
