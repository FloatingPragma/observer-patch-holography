"""A proper cut with zero local response at every wait on the Level 1 wiring."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import networkx as nx
import numpy as np

from .....electric import CHARGE_THIRDS as Q, swap_term
from ....row_14.transfer_clock.gate import compare
from ...coherent_exit.overlap.pairs import chart
from ...coherent_exit.support import (
    MANIFEST,
    Meter,
    kernel,
    require,
    sharp_words,
    source,
)
from ..study import LAUNCH, SENSITIVITY, chart_bound

RAW = Path(__file__).with_name("receipt.json")
GROUPS = ((12, 16, 19), (4, 7, 8), (17, 14, 29))
PROBE = 0
TIPS = (16, 19, 7, 8, 14, 29)
QUIET = {(0, 16), (12, 16), (17, 19)}
# Positive orientation gives the direction of outward current.
N = {
    (0, 4): 1,
    (0, 16): -1,
    (4, 7): -1,
    (4, 8): -1,
    (14, 17): 1,
    (17, 19): -1,
    (17, 29): -1,
}


def verify(g, groups, labels, field, charged):
    require(
        set(sum(groups, ())) | {PROBE} == set(labels) and len(labels) == 10, "owners"
    )
    for t in groups:
        require(
            sum(1 <= labels[v] <= 3 for v in t) == 2
            and sum(labels[v] in [4, 5] for v in t) == 1,
            "local inventory",
        )
    require(
        labels[PROBE] == 4 + charged
        and sorted(labels.values()) == [1, 1, 2, 2, 3, 3, 4, 4, 5, 5],
        "full inventory",
    )
    div = dict.fromkeys(g, 0)
    for (a, b), x in field.items():
        require(g.has_edge(a, b) and a < b, "enrolment")
        div[a] += x
        div[b] -= x
    require(all(div[v] == Q[labels.get(v, 0)] for v in g), "electric balance")
    return F(sum(x * x for x in field.values()), 18)


def move(labels, field, x, y):
    out, values = labels.copy(), field.copy()
    e = tuple(sorted((x, y)))
    sign = 1 if x < y else -1
    before = field.get(e, 0)
    term = swap_term(out[x], out[y], sign * before)
    out[x], out[y] = term.left, term.right
    values[e] = sign * term.flux
    require(term.amplitude == 1 and not term.collar, "exchange")
    return out, values


def pulses(g, labels, values, charged):
    # Every locally reachable weak destination with a genuine charge pulse.
    results = []
    for group in GROUPS:
        root = group[0]
        support = g.subgraph(group)
        paths = nx.single_source_shortest_path(support, root)
        require(len(paths) >= 2, "missing local choice")
        delta = 1 - Q[labels[root]]
        for u, v in combinations(sorted(paths), 2):
            probes = []
            for dest in [u, v]:
                state, f = labels, values
                for a, b in zip(paths[dest], paths[dest][1:]):
                    state, f = move(state, f, a, b)
                require(state[dest] == labels[root], "weak destination")
                verify(g, GROUPS, state, f, charged)
                probes.append(f)
            writes = {
                e: probes[1].get(e, 0) - probes[0].get(e, 0)
                for e in set(probes[0]) | set(probes[1])
            }
            word = [(*e, x) for e, x in sorted(writes.items()) if x]
            require(
                word
                and all(
                    abs(x) == delta and a in group and b in group for a, b, x in word
                ),
                "local pulse",
            )
            results.append(dict(endpoints=[u, v], writes=word))
    require(len(results) == 7, "choice count")
    return results


def geometry(g, m):
    chart_bound(g, m)
    C, k = chart(g)
    edges = sorted(g.edges)
    leaves = set(GROUPS[0])
    seen = {e for e in edges if leaves.intersection(e)}
    require(
        seen == QUIET and seen.issubset({tuple(sorted(e)) for e in nx.bridges(g)}),
        "boundary",
    )
    for edge in seen:
        require(not C[edges.index(edge)].any(), "moving bridge")
    orders = [sorted(tuple(sorted(e)) for e in g.subgraph(t).edges) for t in GROUPS]
    require(orders[0] == [(12, 16)] and all(len(v) == 2 for v in orders[1:]), "senders")
    require(not nx.is_connected(g.subgraph(sum(GROUPS, ()))), "placement")
    H = (C * [F(6, n) for n in k]) @ C.T
    # Per unit of the actual 4 -> 8 contrast on a fresh copy.
    u, v = 4, 8
    x, y = 14, 17
    first = -H[edges.index((u, v)), edges.index((x, y))] / 9
    pot = m.exact[u] - m.exact[v]
    held = F(pot[x] - pot[y], m.den)
    # A receiver with outside access can sum a path across other owners.
    extension = nx.shortest_path(g, 12, 19)
    extra = F(pot[12] - pot[19], m.den)
    require(
        first == -F(2, 87) and abs(held) > SENSITIVITY and abs(extra) > F(1, 4),
        "detectors",
    )
    return dict(
        only_local_edges=orders,
        all_A_readings=sorted(seen),
        active=dict(send=[u, v], listen=[x, y], first=str(first), persistent=str(held)),
        expanded=dict(path=extension, persistent=str(extra)),
    )


def run(archive=False):
    data, g = source(archive)
    require(kernel() == 36, "native columns")
    digest = sha256(LAUNCH.read_bytes()).hexdigest()
    require(digest == data["inputs"]["uniform_release/readings.json"], "launch")
    launch = json.loads(LAUNCH.read_bytes())
    m = Meter(g)
    graph = geometry(g, m)
    labels = {
        **dict(zip(TIPS, [1, 2, 1, 3, 2, 3], strict=True)),
        0: 4,
        12: 4,
        4: 5,
        17: 5,
    }
    positive, P = move(labels, N, 0, 4)
    require(
        move(positive, P, 4, 0) == (labels, N) and P == {**N, (0, 4): -2}, "inverse"
    )
    rows = []
    for s, (stocks, field) in enumerate([(labels, N), (positive, P)]):
        cost = verify(g, GROUPS, stocks, field, s)
        release = launch["outcomes"][3 * s]
        released = F(release["released_work"])
        require(
            release["charge"] == s and cost == F(7 + 3 * s, 18) < released, "low cost"
        )
        # Count sharp launches whose bare gradient already covers this endpoint.
        sites = release["layout"]
        prices = []
        for q in sharp_words(s):
            v = np.array(q, dtype=object)
            prices.append(F(v @ m.exact[np.ix_(sites, sites)] @ v, 18 * m.den))
        count = sum(p >= cost for p in prices)
        require(count == [81, 46][s], "sharp comparison")
        floor = m.work((TIPS, (0 if s else 4, 17)))
        require(floor <= cost and (floor == cost) == (s == 0), "gradient control")
        require((cost * 18).denominator == 1 and 18 * cost >= 7, "integer bound")
        rows.append(
            dict(
                gradient=str(floor),
                labels=sorted(stocks.items()),
                fields=[(*e, x) for e, x in sorted(field.items())],
                local=pulses(g, stocks, field, s),
                cost=str(cost),
                launch=str(released),
                affordable_sharp_count=count,
            )
        )
    r = compare(N, {(0, 4): -3})
    require(-6 * r.phase == F(1, 6) and r.visibility_ppm_lower >= 953000, "clock")
    # Supplied real displacement, deliberately outside the integer minimum.
    phi = m.exact @ np.array([Q[positive.get(i, 0)] for i in range(80)], dtype=object)
    residue = {(a, b): P.get((a, b), 0) - F(phi[a] - phi[b], m.den) for a, b in g.edges}
    R = sum(x * x for x in residue.values()) / 18
    require(
        R == F(5, 9) - F(rows[1]["gradient"]) and all(not residue[e] for e in QUIET),
        "residual",
    )
    alt = {e: N.get(e, 0) - F(4, 3) * x for e, x in residue.items()}
    shifted, other_field = move(labels, alt, 0, 4)
    wn = verify(g, GROUPS, labels, alt, 0)
    wp = verify(g, GROUPS, shifted, other_field, 1)
    meter = compare(alt, {(0, 4): -3})
    require(
        wn == F(7, 18) + 16 * R / 9 < F(rows[0]["launch"])
        and wp == F(5, 9) - 8 * R / 9 < F(rows[1]["launch"])
        and wp - wn == -6 * meter.phase < 0,
        "real reference",
    )
    # At the absolute floor, keep every material reading fixed and
    # deliberately change only the role of the outside reference.
    other = {0: 5, 1: 4, 12: 4, 17: 5, 16: 1, 19: 2, 3: 1, 4: 3, 14: 2, 29: 3}
    field = {
        (0, 3): -1,
        (0, 4): -1,
        (0, 16): -1,
        (14, 17): 1,
        (17, 19): -1,
        (17, 29): -1,
    }
    require(
        verify(g, (GROUPS[0], (1, 3, 4), GROUPS[2]), other, field, 1) == F(1, 3),
        "floor",
    )
    require(
        Q[other[1]] == 0 and sum(Q[c] for v, c in other.items() if v != 1) == 0,
        "neutral relabelling",
    )
    return dict(
        release=data["release"],
        level1_manifest_sha256=MANIFEST,
        sphere_sha256=data["sphere_sha256"],
        launch_sha256=digest,
        groups=GROUPS,
        probe=PROBE,
        geometry=graph,
        preparations=rows,
        transfer=dict(angle=str(r.phase), visibility_ppm_lower=r.visibility_ppm_lower),
        supplied_real=dict(
            residual_work=str(R),
            factor="-4/3",
            N=str(wn),
            P=str(wp),
            angle=str(meter.phase),
        ),
        relabel=dict(
            labels=sorted(other.items()),
            fields=[(*e, x) for e, x in sorted(field.items())],
            probes=[1, 0],
            cost="1/3",
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--create", action="store_true")
    p.add_argument("--archive", action="store_true")
    a = p.parse_args()
    record = run(a.archive)
    text = json.dumps(record, indent=1) + "\n"
    if a.create:
        with RAW.open("x") as f:
            f.write(text)
    else:
        require(RAW.read_text() == text, "record mismatch")
    print(record["geometry"], record["transfer"])
    print([(r["cost"], r["affordable_sharp_count"]) for r in record["preparations"]])
